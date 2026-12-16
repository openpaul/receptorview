"""Write tests/data/translate_biopython.tsv: translations by Biopython, which
tests/translate.rs checks `seq::translate` (and so `seq::codon_to_aa`) against.

Needs Biopython, which the project environment doesn't have: run it with any
Python that has it, e.g. `python scripts/translate_cases.py` in an environment
with `biopython`. The output is committed; rerun only to change the cases.

Columns: group, sequence, frame, Biopython's protein ("-" for empty).
"""

import itertools
import random
import sys
from pathlib import Path

import Bio
from Bio.Seq import translate

OUT = Path(__file__).resolve().parent.parent / "tests" / "data" / "translate_biopython.tsv"
IUPAC = "ACGTRYSWKMBDHVN"


def bio(nt: str, frame: int) -> str:
    """Biopython's standard-table translation of nt from frame, trailing partial codon dropped."""
    s = nt[frame:]
    s = s[: len(s) - len(s) % 3]
    return translate(s) if s else ""


def codons(alphabet: str):
    return ("".join(c) for c in itertools.product(alphabet, repeat=3))


rows = []
add = lambda group, nt, frame=0: rows.append((group, nt, frame, bio(nt, frame) or "-"))

for c in codons("ACGT"):
    add("standard", c)
    add("lowercase", c.lower())
for c in codons("ACGTU"):
    if "U" in c:
        add("rna", c)
for c in codons("ACGTN"):
    if "N" in c:
        add("n", c)
for c in codons(IUPAC):
    if set(c) - set("ACGTN"):
        add("iupac", c)

rnd = random.Random(20261216)
for _ in range(400):
    n = rnd.randrange(0, 91)
    nt = "".join(rnd.choice("ACGT" if rnd.random() < 0.7 else "ACGTN") for _ in range(n))
    for frame in range(3):
        add("random", nt, frame)
for n in range(0, 6):  # short sequences and frames at or past the end
    for frame in range(3):
        add("short", "ATGCA"[:n], frame)

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w") as f:
    f.write(f"# Biopython {Bio.__version__}, standard table; made by scripts/translate_cases.py\n")
    f.write("group\tsequence\tframe\tprotein\n")
    for g, nt, frame, aa in rows:
        f.write(f"{g}\t{nt or '-'}\t{frame}\t{aa}\n")
print(f"{len(rows)} cases → {OUT}", file=sys.stderr)
