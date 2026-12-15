"""Download germline references, with their versions.

Writes
  web/refs/parts/…tsv       one file per source and version (OGRDB set release, KI TCR
                            download, Ensembl release); old ones are kept, never changed
  web/refs/manifest.json    the parts, and per species the versions built from them
  data/references/<id>.tsv  the latest version of each species, built into the app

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

Columns: locus, segment (V/D/J/C), allele, functional (1/0/?), sequence (ungapped coding nt).
Constant genes are cut to their first C_PREFIX nt (CH1 / C exon 1 and a little more), which is
what reads running past J contain; alleles identical over that prefix are merged. A version is
its parts' rows, in the manifest's order, sorted by locus, segment and allele, keeping the
first of a name (src/refs.rs builds old versions the same way).
"""
import datetime
import hashlib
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


def ogrdb_allele_rows(gs: dict) -> list:
    rows = []
    for a in gs["allele_descriptions"]:
        seq = (a.get("coding_sequence") or "").upper()
        if seq:
            func = {True: "1", False: "0"}.get(a.get("functional"), "?")
            rows.append((a["locus"], a["sequence_type"], a["label"], func, seq))
    return rows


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


def assemble(texts: list) -> str:
    """A version from its parts: sorted by locus, segment, allele; first of a name kept."""
    rows = [tuple(l.split("\t")) for t in texts for l in t.splitlines() if l]
    rows.sort(key=lambda r: (r[0], "VDJC".index(r[1]), r[2]))
    seen, out = set(), []
    for r in rows:
        if (r[0], r[2]) not in seen:
            seen.add((r[0], r[2]))
            out.append(r)
    return tsv(out)


class Store:
    """The parts on disk and their manifest entries."""

    def __init__(self, web: Path):
        self.web = web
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


def main(root: Path) -> None:
    store = Store(root / "web")
    release = json.loads(get(f"{ENSEMBL}/info/data?content-type=application/json"))["releases"][0]
    ens = lambda species, genes, key: key if key in store.parts else store.add(
        key, ensembl_constants(species, genes), source="Ensembl", set=f"{species} constant genes",
        version=str(release), date="", url=ENSEMBL)
    species = []

    # human: constants and TCR first (their order in the parts decides which of a duplicate name stays)
    fixed = [ens("homo_sapiens", ENSEMBL_C, f"ensembl/human_c.{release}"),
             store.dated("ki_tcr", ki_tcr_rows(), source="KI TCR", set="human TRA/TRB/TRG/TRD",
                         url="https://gkhlab.gitlab.io/tcr/sequences/")]
    sets = [store.ogrdb_releases(n, OGRDB) for n in OGRDB_SETS] + [store.ogrdb_releases(OGRDB_C_SET, OGRDB, constant=True)]
    species.append(("human", versions(sets, fixed)))

    mouse_c = ens("mus_musculus", ENSEMBL_MOUSE_C, f"ensembl/mouse_c.{release}")
    for sid, ids in MOUSE_SETS.items():
        species.append((sid, versions([store.ogrdb_releases(i, OGRDB_ID) for i in ids], [mouse_c])))

    out = {"parts": dict(sorted(store.parts.items())), "species": []}
    for sid, vs in species:
        name, latin, sources = SPECIES[sid]
        out["species"].append({"id": sid, "name": name, "species": latin, "sources": sources or MOUSE_SOURCES, "versions": vs})
        data = assemble([store.text(k) for k in vs[0]["parts"]])
        (root / "data" / "references" / f"{sid}.tsv").write_text(data)
        print(f"{sid}: {len(vs)} versions, latest {vs[0]['id']} ({data.count(chr(10))} alleles)", file=sys.stderr)
    (root / "web" / "refs" / "manifest.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "."))
