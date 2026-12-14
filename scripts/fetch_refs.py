"""Download human germline references and write data/human_refs.tsv.

IG (IGH, IGK, IGL): OGRDB / AIRR-C human germline sets (CC BY 4.0)
  https://ogrdb.airr-community.org
TR (TRA, TRB, TRG, TRD): Karolinska Institutet human TCR database (Corcoran et al., Immunity 2023)
  https://gkhlab.gitlab.io/tcr/sequences/

Output columns: locus, segment (V/D/J), allele, functional (1/0/?), sequence (ungapped coding nt)
"""
import json
import sys
import urllib.request
from pathlib import Path

OGRDB = "https://ogrdb.airr-community.org/api/germline/set/Homo%20sapiens/{}/published/airr"
OGRDB_SETS = ["IGH_VDJ", "IGKappa_VJ", "IGLambda_VJ"]
GKH = "https://gkhlab.gitlab.io/tcr/sequences/{}.fasta"
GKH_FILES = ["TRAV", "TRAJ", "TRBV", "TRBD", "TRBJ", "TRGV", "TRGJ", "TRDV", "TRDD", "TRDJ"]


def get(url: str) -> str:
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read().decode()


def main(out: Path) -> None:
    rows = []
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
    rows.sort(key=lambda r: (r[0], "VDJ".index(r[1]), r[2]))
    seen, lines = set(), []
    for r in rows:
        if (r[0], r[2]) in seen:
            continue
        seen.add((r[0], r[2]))
        lines.append("\t".join(r))
    out.write_text("\n".join(lines) + "\n")
    print(f"wrote {len(lines)} alleles to {out}", file=sys.stderr)


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "data/human_refs.tsv"))
