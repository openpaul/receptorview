"""Download germline references, with their versions.

Writes
  web/refs/parts/…tsv       one file per source and version (OGRDB set release, KI TCR
                            download, Ensembl release); old ones are kept, their sequences
                            never change (`--anchors` only adds the anchor column)
  web/refs/manifest.json    the parts, and per species the versions built from them

The latest version of each species is built into the app by build.rs from these files.

A version of a species is the state of its OGRDB sets on one release date: for every date on
which one of them had a release, the latest release of each set by then. Its id is that date
as YYYYMMDD. Sources without versions are recorded by download date (YYYYMMDD), and a new
download that is identical to the last one keeps the old date. Ensembl constant genes carry
the Ensembl release. All versions of a species share the current TCR and constant parts:
older ones of those are not available.

Human:

IG (IGH, IGK, IGL): OGRDB / AIRR-C human germline sets (CC BY 4.0)
  https://ogrdb.airr-community.org
TR (TRA, TRB, TRG, TRD): Karolinska Institutet human TCR database (Corcoran et al., Immunity 2023)
  https://gkhlab.gitlab.io/tcr/sequences/ (only “v0.0.1”, no versioned downloads)
Constant genes:
  IGHC: OGRDB / AIRR-C human IGHC germline set (CC BY 4.0), spliced coding sequences
  IGKC, IGLC, TRAC, TRBC, TRGC, TRDC: Ensembl GRCh38 canonical transcripts (CDS), unrestricted

Mouse (IG only; there is no community mouse TCR set, and IMGT is not used):
  IGH V/D/J, IGKV, IGLV per strain, IGKJ / IGLJ (all strains): OGRDB / AIRR-C mouse sets
  (CC BY 4.0). Alleles carry OGRDB's own labels (e.g. IGHV-SDOY), not IMGT names.
  Constant genes: Ensembl GRCm39 (C57BL/6J) canonical CDS for both strains; BALB/c IgG2a is
  matched by Ighg2c and reported as IgG2a/c.

Columns: locus, segment (V/D/J/C), allele, functional (1/0/?), sequence (ungapped coding nt),
anchor: the 0-based start of the V Cys104 or J Trp/Phe118 codon, empty when unknown (src/refs.rs
then finds it by motif). OGRDB alleles take it from their IMGT delineation (V `cdr3_start` − 4,
J `j_cdr3_end` − 1). The KI TCR set has none, so its V and J alleles are numbered with
immunum as fake receptors (examples/germline_anchors.rs; needs cargo).

    python scripts/fetch_refs.py [root]            download new releases
    python scripts/fetch_refs.py [root] --anchors  only add anchors to the parts on disk
Constant genes are cut to their first C_PREFIX nt (CH1 / C exon 1 and a little more), which is
what reads running past J contain; alleles identical over that prefix are merged. A version is
its parts' rows, in the manifest's order, sorted by locus, segment and allele, keeping the
first of a name (src/refs.rs builds old versions the same way).
"""
import datetime
import hashlib
import subprocess
import tempfile
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

# a set and a release ("published" = the latest); mouse sets by id (their names contain "/")
OGRDB = "https://ogrdb.airr-community.org/api/germline/set/Homo%20sapiens/{}/{}/airr"
OGRDB_ID = "https://ogrdb.airr-community.org/api/germline/set/{}/{}/airr"
MOUSE_SETS = {
    # strain: IGH, IGKV, IGLV; plus IGKJ (G00054) and IGLJ (G00055) for all strains
    "mouse_c57bl6": ["G00004", "G00031", "G00012", "G00054", "G00055"],
    "mouse_balbc": ["G00003", "G00029", "G00010", "G00054", "G00055"],
}
ENSEMBL_MOUSE_C = ["Ighm", "Ighd", "Ighg3", "Ighg1", "Ighg2b", "Ighg2c", "Ighe", "Igha", "Igkc", "Iglc1", "Iglc2", "Iglc4"]
OGRDB_SETS = ["IGH_VDJ", "IGKappa_VJ", "IGLambda_VJ"]
GKH = "https://gkhlab.gitlab.io/tcr/sequences/{}.fasta"
GKH_FILES = ["TRAV", "TRAJ", "TRBV", "TRBD", "TRBJ", "TRGV", "TRGJ", "TRDV", "TRDD", "TRDJ"]
OGRDB_C_SET = "IGHC"
ENSEMBL = "https://rest.ensembl.org"
ENSEMBL_C = ["IGKC", "IGLC1", "IGLC2", "IGLC3", "IGLC7", "TRAC", "TRBC1", "TRBC2", "TRGC1", "TRGC2", "TRDC"]
C_PREFIX = 450


def get(url: str, tries: int = 5) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "receptorview-fetch-refs"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode()
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)


def ogrdb_set(url: str) -> dict:
    return json.loads(get(url))["GermlineSet"][0]


def ogrdb_anchor(a: dict, seq: str) -> str:
    """The anchor codon from OGRDB's IMGT delineation (positions are 1-based in `seq`)."""
    if a["sequence_type"] == "V":
        d = [x for x in a.get("v_gene_delineations") or [] if x.get("delineation_scheme") == "IMGT"]
        start = d[0].get("cdr3_start") if d else None
        if start and (d[0].get("unaligned_sequence") or seq).upper() == seq and 4 <= start <= len(seq) + 1:
            return str(start - 4)
    elif a["sequence_type"] == "J" and a.get("j_cdr3_end") and 0 < a["j_cdr3_end"] <= len(seq) - 2:
        return str(a["j_cdr3_end"] - 1)
    return ""


def ogrdb_allele_rows(gs: dict) -> list:
    rows = []
    for a in gs["allele_descriptions"]:
        seq = (a.get("coding_sequence") or "").upper()
        if seq:
            func = {True: "1", False: "0"}.get(a.get("functional"), "?")
            rows.append((a["locus"], a["sequence_type"], a["label"], func, seq, ogrdb_anchor(a, seq)))
    return rows


def immunum_anchors(rows: list, root: Path) -> list:
    """Rows with the anchors immunum finds by numbering fake receptors (TR V and J)."""
    with tempfile.NamedTemporaryFile("w", suffix=".tsv") as f:
        f.write(tsv([r[:5] for r in rows]))
        f.flush()
        out = subprocess.run(["cargo", "run", "-q", "--release", "--example", "germline_anchors", "--", f.name],
                             cwd=root, check=True, capture_output=True, text=True).stdout
    found = {(n, seg): a for n, seg, a in (l.split("\t") for l in out.splitlines())}
    return [tuple(r[:5]) + (found.get((r[2], r[1]), ""),) for r in rows]


def ogrdb_constant_rows(gs: dict) -> list:
    rows = {}
    # prefer described alleles over novel variants (labels with "_"), then by name
    for a in sorted(gs["allele_descriptions"], key=lambda a: ("_" in a["label"], a["label"])):
        seq = (a.get("coding_sequence") or "").upper()[:C_PREFIX]
        if seq and (a["locus"], seq) not in rows:
            func = {True: "1", False: "0"}.get(a.get("functional"), "?")
            rows[(a["locus"], seq)] = (a["locus"], "C", a["label"], func, seq)
    return list(rows.values())


def ensembl_constants(species: str, genes: list) -> list:
    rows = {}
    for gene in genes:
        info = json.loads(get(f"{ENSEMBL}/lookup/symbol/{species}/{gene}?content-type=application/json"))
        tx = info["canonical_transcript"].split(".")[0]
        cds = get(f"{ENSEMBL}/sequence/id/{tx}?type=cds;content-type=text/plain").strip().upper()
        # the CDS starts with the split codon shared with J (reported as N)
        seq = cds.lstrip("N")[:C_PREFIX]
        name = gene.upper()
        rows[(name[:3], seq)] = (name[:3], "C", name, "1", seq)
    return list(rows.values())


def ki_tcr_rows() -> list:
    rows = []
    for name in GKH_FILES:
        label = None
        for line in get(GKH.format(name)).splitlines():
            line = line.strip()
            if line.startswith(">"):
                label = line[1:].split()[0]
            elif line and label:
                rows.append((name[:3], name[3], label, "?", line.upper().replace(".", "")))
                label = None
    return rows


def tsv(rows: list) -> str:
    return "".join("\t".join(r) + "\n" for r in rows)


class Store:
    """The parts on disk and their manifest entries."""

    def __init__(self, web: Path):
        self.web = web
        self.root = web.parent
        path = web / "refs" / "manifest.json"
        self.parts = json.loads(path.read_text())["parts"] if path.exists() else {}
        self.today = datetime.date.today().strftime("%Y%m%d")

    def add(self, key: str, rows: list, **meta) -> str:
        text = tsv(rows)
        file = f"parts/{key}.tsv"
        (self.web / "refs" / file).parent.mkdir(parents=True, exist_ok=True)
        (self.web / "refs" / file).write_text(text)
        self.parts[key] = {**meta, "file": file, "sha256": hashlib.sha256(text.encode()).hexdigest(), "alleles": len(rows)}
        return key

    def text(self, key: str) -> str:
        return (self.web / "refs" / self.parts[key]["file"]).read_text()

    def add_anchors(self) -> None:
        """Give the parts written before anchors existed their anchor column. OGRDB releases are
        fetched again (they don't change; the sequences are checked); the KI TCR set is
        numbered. Sequences, names and dates stay as they are."""
        for key, p in list(self.parts.items()):
            rows = [l.split("\t") for l in self.text(key).splitlines() if l]
            if all(len(r) >= 6 or r[1] in "DC" for r in rows):
                continue
            if p["source"] == "OGRDB":
                gs = ogrdb_set(p["url"] + "/airr")
                new = ogrdb_allele_rows(gs)
            elif p["source"] == "KI TCR":
                new = immunum_anchors(rows, self.root)
            else:
                continue
            if [list(r[:5]) for r in new] != [r[:5] for r in rows]:
                sys.exit(f"{key}: the sequences differ from the part on disk; not changed")
            self.add(key, new, **{k: v for k, v in p.items() if k not in ("file", "sha256", "alleles")})
            print(f"{key}: anchors added ({sum(1 for r in new if r[5])} of {len(new)} rows)", file=sys.stderr)

    def ogrdb_releases(self, address: str, url: str, constant: bool = False) -> list:
        """All releases of an OGRDB set: [(date, key)], oldest first. Releases already on disk
        are not fetched again (they don't change)."""
        latest = ogrdb_set(url.format(address, "published"))
        sid = latest["germline_set_id"].split(":")[-1]
        out = []
        for n in range(1, latest["release_version"] + 1):
            key = f"ogrdb/{sid}.{n}"
            if key not in self.parts or not (self.web / "refs" / self.parts[key]["file"]).exists():
                try:
                    gs = latest if n == latest["release_version"] else ogrdb_set(url.format(address, n))
                except urllib.error.HTTPError as e:
                    print(f"{sid} release {n}: {e}", file=sys.stderr)
                    continue
                rows = ogrdb_constant_rows(gs) if constant else ogrdb_allele_rows(gs)
                self.add(key, rows, source="OGRDB", set=gs["germline_set_name"], ref=gs["germline_set_ref"],
                         version=str(gs["release_version"]), date=gs["release_date"],
                         url=url.format(address, n).replace("/airr", ""))
            out.append((self.parts[key]["date"], key))
        return out

    def dated(self, prefix: str, rows: list, **meta) -> str:
        """A source without versions: keyed by download date, unless identical to the last."""
        digest = hashlib.sha256(tsv(rows).encode()).hexdigest()
        same = [k for k, p in self.parts.items() if k.startswith(prefix + "/") and p["sha256"] == digest]
        if same:
            return max(same)
        # the same sequences as a part from before anchors: that part gets them, keeping its date
        plain = tsv([r[:5] for r in rows])
        old = [k for k, p in self.parts.items() if k.startswith(prefix + "/") and tsv([l.split("\t")[:5] for l in self.text(k).splitlines()]) == plain]
        if old:
            key = max(old)
            return self.add(key, rows, **{k: v for k, v in self.parts[key].items() if k not in ("file", "sha256", "alleles")})
        d = self.today
        return self.add(f"{prefix}/{d}", rows, version=d, date=f"{d[:4]}-{d[4:6]}-{d[6:]}", **meta)


def versions(sets: list, fixed: list) -> list:
    """Versions of a species: one per release date of its OGRDB sets, newest first. `sets`:
    releases per set, the first set required (no version before it exists)."""
    dates = sorted({d for rel in sets for d, _ in rel if d >= min(d for d, _ in sets[0])}, reverse=True)
    out = []
    for d in dates:
        chosen = [max((r for r in rel if r[0] <= d), default=None) for rel in sets]
        out.append({"id": d.replace("-", ""), "date": d, "parts": fixed + [c[1] for c in chosen if c]})
    return out


SPECIES = {
    "human": ("Human", "Homo sapiens",
              "IG V/D/J/IGHC: OGRDB / AIRR-C (CC BY 4.0); TR V/D/J: KI TCR database (Corcoran et al. 2023); "
              "IGKC/IGLC/TR C: Ensembl GRCh38"),
    "mouse_c57bl6": ("Mouse C57BL/6 (antibodies only)", "Mus musculus C57BL/6", None),
    "mouse_balbc": ("Mouse BALB/c (antibodies only)", "Mus musculus BALB/c", None),
}
MOUSE_SOURCES = ("IG V/D/J: OGRDB / AIRR-C mouse sets (CC BY 4.0), OGRDB allele labels; "
                 "C genes: Ensembl GRCm39 (C57BL/6J). No TCR genes.")


def write_manifest(root: Path, store: Store, species: list) -> None:
    out = {"parts": dict(sorted(store.parts.items())), "species": species}
    (root / "web" / "refs" / "manifest.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")


def main(root: Path, anchors_only: bool = False) -> None:
    store = Store(root / "web")
    store.add_anchors()
    if anchors_only:
        old = json.loads((root / "web" / "refs" / "manifest.json").read_text())["species"]
        write_manifest(root, store, old)
        return
    release = json.loads(get(f"{ENSEMBL}/info/data?content-type=application/json"))["releases"][0]
    ens = lambda species, genes, key: key if key in store.parts else store.add(
        key, ensembl_constants(species, genes), source="Ensembl", set=f"{species} constant genes",
        version=str(release), date="", url=ENSEMBL)
    species = []

    # human: constants and TCR first (their order in the parts decides which of a duplicate name stays)
    fixed = [ens("homo_sapiens", ENSEMBL_C, f"ensembl/human_c.{release}"),
             store.dated("ki_tcr", immunum_anchors(ki_tcr_rows(), root), source="KI TCR", set="human TRA/TRB/TRG/TRD",
                         url="https://gkhlab.gitlab.io/tcr/sequences/")]
    sets = [store.ogrdb_releases(n, OGRDB) for n in OGRDB_SETS] + [store.ogrdb_releases(OGRDB_C_SET, OGRDB, constant=True)]
    species.append(("human", versions(sets, fixed)))

    mouse_c = ens("mus_musculus", ENSEMBL_MOUSE_C, f"ensembl/mouse_c.{release}")
    for sid, ids in MOUSE_SETS.items():
        species.append((sid, versions([store.ogrdb_releases(i, OGRDB_ID) for i in ids], [mouse_c])))

    out = []
    for sid, vs in species:
        name, latin, sources = SPECIES[sid]
        out.append({"id": sid, "name": name, "species": latin, "sources": sources or MOUSE_SOURCES, "versions": vs})
        print(f"{sid}: {len(vs)} versions, latest {vs[0]['id']}", file=sys.stderr)
    write_manifest(root, store, out)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main(Path(args[0] if args else "."), anchors_only="--anchors" in sys.argv)
