"""Download germline references and write data/references/{human,mouse_c57bl6,mouse_balbc}.tsv.

Human:

IG (IGH, IGK, IGL): OGRDB / AIRR-C human germline sets (CC BY 4.0)
  https://ogrdb.airr-community.org
TR (TRA, TRB, TRG, TRD): Karolinska Institutet human TCR database (Corcoran et al., Immunity 2023)
  https://gkhlab.gitlab.io/tcr/sequences/
Constant genes:
  IGHC: OGRDB / AIRR-C human IGHC germline set (CC BY 4.0), spliced coding sequences
  IGKC, IGLC, TRAC, TRBC, TRGC, TRDC: Ensembl GRCh38 canonical transcripts (CDS), unrestricted

Mouse (IG only; there is no community mouse TCR set, and IMGT is not used):
  IGH V/D/J, IGKV, IGLV per strain, IGKJ / IGLJ (all strains): OGRDB / AIRR-C mouse sets
  (CC BY 4.0). Alleles carry OGRDB's own labels (e.g. IGHV-SDOY), not IMGT names.
  Constant genes: Ensembl GRCm39 (C57BL/6J) canonical CDS for both strains; BALB/c IgG2a is
  matched by Ighg2c and reported as IgG2a/c.

Output columns: locus, segment (V/D/J/C), allele, functional (1/0/?), sequence (ungapped coding nt).
Constant genes are cut to their first C_PREFIX nt (CH1 / C exon 1 and a little more), which is
what reads running past J contain; alleles identical over that prefix are merged.
"""
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

OGRDB = "https://ogrdb.airr-community.org/api/germline/set/Homo%20sapiens/{}/published/airr"
# mouse sets are addressed by id (their names contain "/")
OGRDB_ID = "https://ogrdb.airr-community.org/api/germline/set/{}/published/airr"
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


def constant_genes() -> list:
    rows = {}
    gs = json.loads(get(OGRDB.format(OGRDB_C_SET)))["GermlineSet"][0]
    # prefer described alleles over novel variants (labels with "_"), then by name
    alleles = sorted(gs["allele_descriptions"], key=lambda a: ("_" in a["label"], a["label"]))
    for a in alleles:
        seq = (a.get("coding_sequence") or "").upper()[:C_PREFIX]
        if seq and (a["locus"], seq) not in rows:
            func = {True: "1", False: "0"}.get(a.get("functional"), "?")
            rows[(a["locus"], seq)] = (a["locus"], "C", a["label"], func, seq)
    rows.update(ensembl_constants("homo_sapiens", ENSEMBL_C))
    return list(rows.values())


def ensembl_constants(species: str, genes: list) -> dict:
    rows = {}
    for gene in genes:
        info = json.loads(get(f"{ENSEMBL}/lookup/symbol/{species}/{gene}?content-type=application/json"))
        tx = info["canonical_transcript"].split(".")[0]
        cds = get(f"{ENSEMBL}/sequence/id/{tx}?type=cds;content-type=text/plain").strip().upper()
        # the CDS starts with the split codon shared with J (reported as N)
        seq = cds.lstrip("N")[:C_PREFIX]
        name = gene.upper()
        rows[(name[:3], seq)] = (name[:3], "C", name, "1", seq)
    return rows


def ogrdb_rows(url: str) -> list:
    gs = json.loads(get(url))["GermlineSet"][0]
    rows = []
    for a in gs["allele_descriptions"]:
        seq = (a.get("coding_sequence") or "").upper()
        if seq:
            func = {True: "1", False: "0"}.get(a.get("functional"), "?")
            rows.append((a["locus"], a["sequence_type"], a["label"], func, seq))
    return rows


def write(rows: list, out: Path) -> None:
    rows.sort(key=lambda r: (r[0], "VDJC".index(r[1]), r[2]))
    seen, lines = set(), []
    for r in rows:
        if (r[0], r[2]) in seen:
            continue
        seen.add((r[0], r[2]))
        lines.append("\t".join(r))
    out.write_text("\n".join(lines) + "\n")
    print(f"wrote {len(lines)} alleles to {out}", file=sys.stderr)


def human(out: Path) -> None:
    rows = constant_genes()
    for name in OGRDB_SETS:
        rows += ogrdb_rows(OGRDB.format(name))
    for name in GKH_FILES:
        label = None
        for line in get(GKH.format(name)).splitlines():
            line = line.strip()
            if line.startswith(">"):
                label = line[1:].split()[0]
            elif line and label:
                rows.append((name[:3], name[3], label, "?", line.upper().replace(".", "")))
                label = None
    write(rows, out)


def mouse(out_dir: Path) -> None:
    constants = list(ensembl_constants("mus_musculus", ENSEMBL_MOUSE_C).values())
    for name, ids in MOUSE_SETS.items():
        rows = list(constants)
        for set_id in ids:
            rows += ogrdb_rows(OGRDB_ID.format(set_id))
        write(rows, out_dir / f"{name}.tsv")


if __name__ == "__main__":
    out_dir = Path(sys.argv[1] if len(sys.argv) > 1 else "data/references")
    human(out_dir / "human.tsv")
    mouse(out_dir)
