"""Download human germline references and write data/references/human.tsv.

IG (IGH, IGK, IGL): OGRDB / AIRR-C human germline sets (CC BY 4.0)
  https://ogrdb.airr-community.org
TR (TRA, TRB, TRG, TRD): Karolinska Institutet human TCR database (Corcoran et al., Immunity 2023)
  https://gkhlab.gitlab.io/tcr/sequences/
Constant genes:
  IGHC: OGRDB / AIRR-C human IGHC germline set (CC BY 4.0), spliced coding sequences
  IGKC, IGLC, TRAC, TRBC, TRGC, TRDC: Ensembl GRCh38 canonical transcripts (CDS), unrestricted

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
    for gene in ENSEMBL_C:
        info = json.loads(get(f"{ENSEMBL}/lookup/symbol/homo_sapiens/{gene}?content-type=application/json"))
        tx = info["canonical_transcript"].split(".")[0]
        cds = get(f"{ENSEMBL}/sequence/id/{tx}?type=cds;content-type=text/plain").strip().upper()
        # the CDS starts with the split codon shared with J (reported as N)
        seq = cds.lstrip("N")[:C_PREFIX]
        rows[(gene[:3], seq)] = (gene[:3], "C", gene, "1", seq)
    return list(rows.values())


def main(out: Path) -> None:
    rows = constant_genes()
    for name in OGRDB_SETS:
        gs = json.loads(get(OGRDB.format(name)))["GermlineSet"][0]
        for a in gs["allele_descriptions"]:
            seq = (a.get("coding_sequence") or "").upper()
            if not seq:
                continue
            func = {True: "1", False: "0"}.get(a.get("functional"), "?")
            rows.append((a["locus"], a["sequence_type"], a["label"], func, seq))
    for name in GKH_FILES:
        label = None
        for line in get(GKH.format(name)).splitlines():
            line = line.strip()
            if line.startswith(">"):
                label = line[1:].split()[0]
            elif line and label:
                rows.append((name[:3], name[3], label, "?", line.upper().replace(".", "")))
                label = None
    rows.sort(key=lambda r: (r[0], "VDJC".index(r[1]), r[2]))
    seen, lines = set(), []
    for r in rows:
        if (r[0], r[2]) in seen:
            continue
        seen.add((r[0], r[2]))
        lines.append("\t".join(r))
    out.write_text("\n".join(lines) + "\n")
    print(f"wrote {len(lines)} alleles to {out}", file=sys.stderr)


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "data/references/human.tsv"))
