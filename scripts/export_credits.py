"""Collect what receptorview ships — versions and licences — into web/credits.json.

The page shows this on a first visit and from About, so it has to be true rather than
hand-written: Rust crates come from `cargo metadata`, browser libraries from the vendor
package.json and their own package.json licence fields. Models and germline data are
described here, since their terms come from their publications, not from a package.

Usage: python scripts/export_credits.py [--out web/credits.json]
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Model weights: how each is built and served. Sizes are filled in from web/models when it
# is there (the models are built separately with `pixi run models`).
MODELS = [
    {
        "name": "ImmuneBuilder",
        "what": "3D structure of an Fv, nanobody or TCR",
        "files": ["antibody.onnx", "nanobody.onnx", "tcr.onnx"],
        "code": "BSD-3-Clause (Abanades et al. 2023)",
        "weights": "CC BY 4.0 — Zenodo 7258553 / 10892159",
        "served": "exported to ONNX, float32, unchanged weights",
    },
    {
        "name": "AbLang2 / TCRLang",
        "what": "per-residue likelihood of antibody (AbLang2) and TCR (TCRLang) sequences",
        "files": ["ablang2.onnx", "tcrlang.onnx"],
        "code": "BSD-3-Clause (Olsen, Moal & Deane)",
        "weights": "Zenodo 10185169 / 11208211",
        "served": "exported to ONNX, then quantized to int8 (about 160 MB to 57 MB each); "
        "per-residue scores correlate 0.99 with the float32 model, mean difference 0.04 log units",
    },
]

DATA = [
    {
        "name": "OGRDB / AIRR-C germline sets",
        "what": "human and mouse IG V, D, J and human IGHC genes",
        "licence": "CC BY 4.0",
        "url": "https://ogrdb.airr-community.org",
        "commercial": "free to use with attribution",
    },
    {
        "name": "Karolinska Institutet human TCR database",
        "what": "human TRA, TRB, TRG and TRD genes (Corcoran et al., Immunity 2023)",
        "licence": "academic use; the authors ask non-academic users to contact them",
        "url": "https://gkhlab.gitlab.io/tcr/",
        "commercial": "ask the authors first",
    },
    {
        "name": "Ensembl",
        "what": "constant genes (GRCh38, GRCm39)",
        "licence": "no restrictions (EMBL-EBI terms of use)",
        "url": "https://www.ensembl.org",
        "commercial": "free to use",
    },
]

NOTES = {
    "privacy": "Sequences, projects and exports stay in this browser: nothing is uploaded. Models and germline sets are downloaded from this site.",
    "models": "Models are downloaded only when you first use them and kept in this browser's Cache Storage; you can delete them from the 3D card. They run locally through ONNX Runtime Web (WebAssembly), on one thread unless the site is cross-origin isolated.",
    "commercial": "receptorview's own code is MIT, and most of what it ships is MIT, Apache-2.0 or BSD-3. Two things need your own check before commercial use: the Karolinska TCR database asks non-academic users to contact its authors, and CC BY 4.0 data (OGRDB sets, ImmuneBuilder weights) must be attributed. Model weights keep the terms of their publications.",
    "warranty": "Alpha software, no warranty, not a medical device and not for diagnostic use. Results can be wrong; check calls that matter against another tool.",
}


def rust_crates():
    out = subprocess.run(["cargo", "metadata", "--format-version", "1"], cwd=HERE, capture_output=True, text=True, check=True).stdout
    meta = json.loads(out)
    by_name = {p["name"]: p for p in meta["packages"]}
    root = by_name["receptorview"]
    direct = sorted({d["name"] for d in root["dependencies"]})
    crates = [{"name": n, "version": by_name[n]["version"], "licence": by_name[n].get("license")} for n in direct if n in by_name]
    return root, crates, len(by_name) - 1


def js_libs():
    pkg = json.load(open(os.path.join(HERE, "tools", "package.json")))
    libs = []
    for name, version in sorted(pkg["dependencies"].items()):
        if name == "esbuild":
            continue  # a build tool, not shipped to the browser
        licence = None
        p = os.path.join(HERE, "tools", "node_modules", name, "package.json")
        if os.path.exists(p):
            licence = json.load(open(p)).get("license")
        libs.append({"name": name, "version": version, "licence": licence})
    return libs


def model_sizes(models_dir):
    meta_path = os.path.join(models_dir, "models.json")
    meta = json.load(open(meta_path)) if os.path.exists(meta_path) else {}
    out = []
    for m in MODELS:
        m = dict(m)
        sizes = [os.path.getsize(os.path.join(models_dir, f)) for f in m.pop("files") if os.path.exists(os.path.join(models_dir, f))]
        m["bytes"] = max(sizes) if sizes else None
        out.append(m)
    return out, bool(meta)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "web", "credits.json"))
    ap.add_argument("--models", default=os.path.join(HERE, "web", "models"))
    args = ap.parse_args()
    root, crates, total = rust_crates()
    models, _ = model_sizes(args.models)
    credits = {
        "app": {"name": "receptorview", "version": root["version"], "licence": root.get("license")},
        "rust": crates,
        "rust_total": total,
        "js": js_libs(),
        "models": models,
        "data": DATA,
        "notes": NOTES,
    }
    json.dump(credits, open(args.out, "w"), indent=1)
    print(f"{args.out}: {len(crates)} crates ({total} with their dependencies), {len(credits['js'])} browser libraries", file=sys.stderr)


if __name__ == "__main__":
    main()
