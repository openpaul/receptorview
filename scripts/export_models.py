"""Export ImmuneBuilder structure models to ONNX for in-browser prediction.

ImmuneBuilder (Abanades et al. 2023, https://github.com/oxpig/ImmuneBuilder, BSD-3)
weights: Zenodo 7258553 / 10892159 (CC BY 4.0).

The exported graph maps (node_features [N,23], aatype [N] int64) to atom14 coordinates
[N,14,3] (NaN for absent atoms). It reproduces StructureModule.forward, with the
sequence-indexed atom construction turned into constant lookup tables so it exports.

Usage: python scripts/export_models.py [--out web/models] [--cache build/immunebuilder] [--src DIR]

Downloads the pinned ImmuneBuilder source and the weights into the cache directory unless
they are already there (or --src is given), then writes <out>/{antibody,nanobody,tcr}.onnx
and <out>/models.json. Run it with `pixi run models`.
"""
import argparse
import io
import tarfile
import json
import os
import sys
import urllib.request

import numpy as np
import torch

MODELS = {
    # name: (zenodo url, embed_dim)
    "antibody": ("https://zenodo.org/record/7258553/files/antibody_model_1?download=1", 128),
    "nanobody": ("https://zenodo.org/record/7258553/files/nanobody_model_1?download=1", 128),
    "tcr": ("https://zenodo.org/records/10892159/files/tcr_model_3?download=1", 128),
}
RESTYPES = "ARNDCQEGHILKMFPSTWYV"
IB_COMMIT = "0df4e2ad82a1aa60f37ea9dae335d1198159ef78"
IB_TARBALL = f"https://github.com/oxpig/ImmuneBuilder/archive/{IB_COMMIT}.tar.gz"


def fetch_source(cache):
    """Download and unpack ImmuneBuilder at the pinned commit; return the source directory."""
    src = os.path.join(cache, f"ImmuneBuilder-{IB_COMMIT}")
    if not os.path.isdir(os.path.join(src, "ImmuneBuilder")):
        print(f"downloading ImmuneBuilder {IB_COMMIT[:10]}", file=sys.stderr)
        with urllib.request.urlopen(IB_TARBALL) as r:
            data = r.read()
        with tarfile.open(fileobj=io.BytesIO(data)) as tf:
            members = [m for m in tf.getmembers() if m.name.startswith(f"ImmuneBuilder-{IB_COMMIT}/ImmuneBuilder/") and m.isfile()]
            tf.extractall(cache, members=members, filter="data")
    return src


def load_ib(src):
    """Import only models/rigids/constants (the package __init__ pulls in OpenMM and ANARCI)."""
    import importlib.util
    import types

    pkg = types.ModuleType("ImmuneBuilder")
    pkg.__path__ = [os.path.join(src, "ImmuneBuilder")]
    sys.modules["ImmuneBuilder"] = pkg
    mods = {}
    for name in ["constants", "rigids", "models"]:
        spec = importlib.util.spec_from_file_location(f"ImmuneBuilder.{name}", os.path.join(src, "ImmuneBuilder", f"{name}.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules[f"ImmuneBuilder.{name}"] = m
        spec.loader.exec_module(m)
        mods[name] = m
    return mods


def tables(C):
    """Per-residue-type constants, index 20 (unknown) uses alanine."""
    letters = list(RESTYPES) + ["A"]
    psi_d, chi_o, atom_pos, atom_frame, mask = [], [], [], [], []
    for x in letters:
        psi_d.append(np.linalg.norm(C.rel_pos[x][2][1]))
        chi_o.append([
            C.rel_pos[x][3][1],
            C.rigid_group_atom_positions2[x][C.chi2_centers[x]][1],
            C.rigid_group_atom_positions2[x][C.chi3_centers[x]][1],
            C.rigid_group_atom_positions2[x][C.chi4_centers[x]][1],
        ])
        atom_pos.append([C.rel_pos[x][j][1] for j in range(14)])
        atom_frame.append([max(C.rel_pos[x][j][0] - 2, 0) for j in range(14)])
        mask.append(C.residue_atoms_mask[x])
    f = lambda a, dt=torch.float32: torch.tensor(np.array(a), dtype=dt)
    return f(psi_d), f(chi_o), f(atom_pos), f(atom_frame, torch.int64), f(mask, torch.bool)


def compose(r1, t1, r2, t2):
    return r1 @ r2, (r1 @ t2.unsqueeze(-1)).squeeze(-1) + t1


def torsion_rigid(tors, d):
    c, s = tors[..., 0], tors[..., 1]
    z, o = torch.zeros_like(c), torch.ones_like(c)
    r = torch.stack([-o, z, z, z, c, s, z, s, -c], -1).reshape(*c.shape, 3, 3)
    t = torch.stack([d, z, z], -1)
    return r, t


def x_axis_to(v):
    c, b, a = v[..., 0], v[..., 1], v[..., 2]
    n = (c ** 2 + a ** 2 + b ** 2 + 1e-16) ** 0.5
    a, b, c = a / n, b / n, -c / n
    k = (1 - c) / (a ** 2 + b ** 2 + 1e-8)
    r = torch.stack([-c, b, -a, b, 1 - k * b ** 2, a * b * k, a, -a * b * k, k * a ** 2 - 1], -1).reshape(*c.shape, 3, 3)
    return r, torch.zeros_like(v)


class Exportable(torch.nn.Module):
    def __init__(self, sm, C):
        super().__init__()
        self.sm = sm
        psi_d, chi_o, atom_pos, atom_frame, mask = tables(C)
        self.register_buffer("psi_d", psi_d)
        self.register_buffer("chi_o", chi_o)
        self.register_buffer("atom_pos", atom_pos)
        self.register_buffer("atom_frame", atom_frame)
        self.register_buffer("mask", mask)
        from ImmuneBuilder.rigids import Rigid, Rot, Vector
        self.Rigid, self.Rot, self.Vector = Rigid, Rot, Vector

    def forward(self, node_features, aatype):
        sm, Rigid, Rot, Vector = self.sm, self.Rigid, self.Rot, self.Vector
        zeros = node_features[:, 0] * 0
        ones = zeros + 1
        rigid = Rigid(Vector(zeros, zeros, zeros), Rot(ones, zeros, zeros, zeros, ones, zeros, zeros, zeros, ones))
        n = node_features.shape[-2]
        rel = torch.arange(n)[None] - torch.arange(n)[:, None]
        rel = rel.clamp(min=-sm.rel_pos_dim, max=sm.rel_pos_dim) + sm.rel_pos_dim
        rel = sm.edge_embed(torch.nn.functional.one_hot(rel, num_classes=2 * sm.rel_pos_dim + 1).to(node_features.dtype))
        h = sm.node_embed(node_features)
        for layer in sm.layers:
            edge = torch.cat([rigid.origin.unsqueeze(-1).dist(rigid.origin).unsqueeze(-1), rel], dim=-1)
            h, rigid = layer(h, edge, rigid)
        tors, _ = sm.layers[-1].torsion_angles(sm.node_embed(node_features), h)

        o, r = rigid.origin, rigid.rot
        bb_t = torch.stack([o.x, o.y, o.z], -1)
        bb_r = torch.stack([r.xx, r.xy, r.xz, r.yx, r.yy, r.yz, r.zx, r.zy, r.zz], -1).reshape(-1, 3, 3)

        chi_o = self.chi_o[aatype]  # [N,4,3]
        frames_r, frames_t = [bb_r], [bb_t]
        pr, pt = torsion_rigid(tors[:, 0], self.psi_d[aatype])
        r_, t_ = compose(bb_r, bb_t, pr, pt)
        frames_r.append(r_); frames_t.append(t_)
        prev_r, prev_t = bb_r, bb_t
        for k in range(4):
            v = chi_o[:, k]
            xr, xt = x_axis_to(v)
            tr, tt = torsion_rigid(tors[:, k + 1], (v ** 2).sum(-1) ** 0.5)
            lr, lt = compose(xr, xt, tr, tt)
            prev_r, prev_t = compose(prev_r, prev_t, lr, lt)
            frames_r.append(prev_r); frames_t.append(prev_t)
        fr = torch.stack(frames_r, 1)  # [N,6,3,3]
        ft = torch.stack(frames_t, 1)  # [N,6,3]

        idx = self.atom_frame[aatype]  # [N,14]
        gr = torch.gather(fr, 1, idx[:, :, None, None].expand(-1, -1, 3, 3))
        gt = torch.gather(ft, 1, idx[:, :, None].expand(-1, -1, 3))
        atoms = (gr @ self.atom_pos[aatype].unsqueeze(-1)).squeeze(-1) + gt  # [N,14,3]
        nan = torch.full_like(atoms, float("nan"))
        atoms = torch.where(self.mask[aatype].unsqueeze(-1), atoms, nan)

        # clash filter, as in StructureModule.forward
        ds = torch.linalg.norm(atoms[None, :, None] - atoms[:, None, :, None], dim=-1)
        ds = torch.where(torch.isnan(ds) | (ds == 0.0), torch.full_like(ds, 10.0), ds)
        min_ds = ds.min(dim=-1)[0].min(dim=-1)[0].min(dim=-1)[0]
        side = (torch.arange(14) >= 5)[None, :] & (min_ds < 0.2)[:, None]
        return torch.where(side.unsqueeze(-1), nan, atoms)


def encode(chains):
    """chains: list of sequences (H then L, or B then A); one-hot aa (21) + chain (2)."""
    feats, aat = [], []
    for j, seq in enumerate(chains):
        for c in seq:
            a = RESTYPES.index(c) if c in RESTYPES else 20
            v = np.zeros(23, np.float32); v[a] = 1; v[21 + j] = 1
            feats.append(v); aat.append(a)
    return torch.tensor(np.array(feats)), torch.tensor(aat, dtype=torch.int64)


TRASTUZUMAB = [
    "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS",
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK",
]


def main(src, wdir, out):
    mods = load_ib(src)
    os.makedirs(out, exist_ok=True)
    os.makedirs(wdir, exist_ok=True)
    meta = {"immunebuilder": IB_COMMIT, "restypes": RESTYPES, "residue_atoms": {k: mods["constants"].residue_atoms[k] for k in RESTYPES}, "models": {}}
    for name, (url, dim) in MODELS.items():
        wpath = os.path.join(wdir, f"{name}_model")
        if not os.path.exists(wpath):
            print(f"downloading {name} weights", file=sys.stderr)
            urllib.request.urlretrieve(url, wpath)
        sm = mods["models"].StructureModule(rel_pos_dim=64, embed_dim=dim)
        sm.load_state_dict(torch.load(wpath, map_location="cpu", weights_only=True))
        sm.eval()
        model = Exportable(sm, mods["constants"]).eval()
        chains = TRASTUZUMAB[:1] if name == "nanobody" else TRASTUZUMAB
        x, aat = encode(chains)
        onnx_path = os.path.join(out, f"{name}.onnx")
        torch.onnx.export(model, (x, aat), onnx_path, input_names=["node_features", "aatype"], output_names=["atoms"],
                          dynamic_axes={"node_features": {0: "n"}, "aatype": {0: "n"}, "atoms": {0: "n"}},
                          opset_version=17, dynamo=False)
        # parity with the original module
        import onnxruntime as ort
        sess = ort.InferenceSession(onnx_path, providers=["CPUExecutionProvider"])
        got = sess.run(None, {"node_features": x.numpy(), "aatype": aat.numpy()})[0]
        with torch.no_grad():
            ref = sm(x, "".join(chains))[0].numpy()
        both = ~np.isnan(ref) & ~np.isnan(got)
        assert (np.isnan(ref) == np.isnan(got)).all(), "NaN pattern differs"
        diff = np.abs(ref[both] - got[both]).max()
        print(f"{name}: {os.path.getsize(onnx_path) / 1e6:.1f} MB, max atom diff vs PyTorch {diff:.2e} Å", file=sys.stderr)
        assert diff < 1e-2
        meta["models"][name] = {"file": f"{name}.onnx", "weights": url, "chains": 1 if name == "nanobody" else 2,
                                "bytes": os.path.getsize(onnx_path)}
    with open(os.path.join(out, "models.json"), "w") as fh:
        json.dump(meta, fh, indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default="web/models")
    ap.add_argument("--cache", default="build/immunebuilder")
    ap.add_argument("--src", help="existing ImmuneBuilder checkout (skips the download)")
    a = ap.parse_args()
    os.makedirs(a.cache, exist_ok=True)
    main(a.src or fetch_source(a.cache), os.path.join(a.cache, "weights"), a.out)
