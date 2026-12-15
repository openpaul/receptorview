"""IgBLAST germline databases from receptorview's germline set, so both tools compare
against the same genes. Writes {ig,tr}_{V,D,J}.fasta and a J auxiliary file (coding frame
and CDR3 end per J allele, from its Trp/Phe118 codon) in out_dir; build the databases with
makeigblastdb.

    python bench/igblast_db.py data/references/human.tsv out_dir
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from simulate import j_anchor, load  # noqa: E402

CHAIN = {"IGH": "JH", "IGK": "JK", "IGL": "JL", "TRA": "JA", "TRB": "JB", "TRG": "JG", "TRD": "JD"}


def main():
    ref, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    by = load(ref)
    aux = []
    for kind, loci in [("ig", ["IGH", "IGK", "IGL"]), ("tr", ["TRA", "TRB", "TRG", "TRD"])]:
        for seg in "VDJ":
            lines = []
            for locus in loci:
                for name, _, seq in by.get((locus, seg), []):
                    lines.append(f">{name}\n{seq}")
                    if seg == "J":
                        a = j_anchor(seq)
                        if a is not None:
                            aux.append(f"{name}\t{a % 3}\t{CHAIN[locus]}\t{a - 1}\t0")
            (out / f"{kind}_{seg}.fasta").write_text("\n".join(lines) + "\n")
    (out / "receptorview_gl.aux").write_text("\n".join(aux) + "\n")


if __name__ == "__main__":
    main()
