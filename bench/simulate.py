"""Simulate V(D)J rearrangements with a known truth, for benchmarking.

Uses the built-in human germline set (`cargo run --example germline -- human`): functional V and J alleles
whose conserved codons (V Cys104, J Trp/Phe118; the germline set's anchors, else by motif)
are canonical, and D genes for IGH, TRB and TRD.
The seven loci (IGH, IGK, IGL, TRA, TRB, TRG, TRD) take turns, so each gets n/7 sequences,
and antibodies of each locus cycle through the mutation rates.
Each sequence: the full V (from codon 1, trimmed 0-6 nt at its 3' end, never into the Cys
codon), N1, D (IGH/TRB/TRD, trimmed 0-4 nt at both ends), N2, J (trimmed 0-6 nt at its 5' end,
never into the Trp/Phe codon). Antibodies get somatic mutations in V and J at 0, 2, 5, 10
or 15 % (never in the conserved codons, never making a stop codon). About 10 % of the
sequences are made out of frame on purpose (productive = F).

Writes FASTA and a truth TSV: sequence_id, locus, v_call, d_call, j_call, junction,
productive, shm. Alleles identical over the used part are listed with commas.

    python bench/simulate.py human.tsv 14000 out_dir [seed]
"""
import random
import re
import sys
from pathlib import Path

CODON = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
}


def translate(s: str, frame: int = 0) -> str:
    return "".join(CODON.get(s[i : i + 3], "X") for i in range(frame, len(s) - 2, 3))


def v_anchor(seq: str):
    """Start of the Cys104 codon: the Cys of Y/F-x-C near the V end (frame 0; YYC, YFC, and
    TRBV's YLC, YIC, YRC)."""
    aa = translate(seq)
    hits = [m.start() + 2 for m in re.finditer("(?=[YF].C)", aa) if m.start() + 2 >= len(aa) - 15]
    return 3 * hits[0] if hits else None  # "…YYCC…" (IGLV2): the first Cys


def j_anchor(seq: str):
    """Start of the Trp/Phe118 codon: W/F-G-x-G in any frame."""
    for f in range(3):
        m = re.search("[WF]G.G", translate(seq, f))
        if m:
            return f + 3 * m.start()
    return None


def load(path: Path):
    """(locus, segment) -> [(name, functional, sequence, anchor)]; the anchor is the germline
    set's own (OGRDB's delineation, or immunum's numbering), else found by motif."""
    by = {}
    for line in path.read_text().splitlines():
        locus, seg, name, func, seq, *rest = line.split("\t")
        given = int(rest[0]) if rest and rest[0] else None
        anchor = given if given is not None else v_anchor(seq) if seg == "V" else j_anchor(seq) if seg == "J" else None
        by.setdefault((locus, seg), []).append((name, func, seq, anchor))
    return by


def usable(by, locus):
    vs = [(n, s, a) for n, f, s, a in by.get((locus, "V"), []) if f != "0" and len(s) > 250 and translate(s).count("*") == 0]
    vs = [v for v in vs if v[2] is not None and translate(v[1][v[2] : v[2] + 3]) == "C"]
    js = [(n, s, a) for n, f, s, a in by.get((locus, "J"), []) if f != "0"]
    js = [j for j in js if j[2] is not None and translate(j[1][j[2] : j[2] + 3]) in ("W", "F")]
    ds = [(n, s) for n, f, s, _ in by.get((locus, "D"), []) if f != "0"]
    return vs, ds, js


def same_as(alleles, name, part):
    """All alleles whose sequence contains `part` where `name` has it (ties)."""
    return sorted(n for n, s, *_ in alleles if part in s)


def main():
    ref, n, out = Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
    out.mkdir(parents=True, exist_ok=True)
    by = load(ref)
    loci = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"]
    rates = [0, 0.02, 0.05, 0.10, 0.15]
    pools = {l: usable(by, l) for l in loci}
    made = {l: 0 for l in loci}
    fasta, truth = [], ["sequence_id\tlocus\tv_call\td_call\tj_call\tjunction\tproductive\tshm"]
    k = 0
    while k < n:
        locus = loci[k % len(loci)]  # take turns: even coverage
        vs, ds, js = pools[locus]
        vn, vseq, va = rng.choice(vs)
        jn, jseq, ja = rng.choice(js)
        v_keep = len(vseq) - rng.randint(0, 6)
        v_keep = max(v_keep, va + 3)
        j_from = min(rng.randint(0, 6), ja)
        n_rand = lambda m: "".join(rng.choice("ACGT") for _ in range(rng.randint(0, m)))
        parts = [vseq[:v_keep], n_rand(8)]
        dn = ""
        if locus in ("IGH", "TRB", "TRD") and ds:
            dn, dseq = rng.choice(ds)
            a, b = rng.randint(0, 4), rng.randint(0, 4)
            dpart = dseq[a : max(a + 4, len(dseq) - b)]
            parts += [dpart, n_rand(8)]
        productive = rng.random() > 0.1
        # junction: from the V Cys codon to the end of the J Trp/Phe codon
        middle = "".join(parts[1:])
        jun_len = (v_keep - va) + len(middle) + (ja + 3 - j_from)
        pad = (3 - jun_len % 3) % 3  # makes the junction in frame
        if not productive:
            pad = (pad + rng.choice([1, 2])) % 3  # anything else puts it out of frame
        middle += "".join(rng.choice("ACGT") for _ in range(pad))
        seq = vseq[:v_keep] + middle + jseq[j_from:]
        v_end, j_start = v_keep, v_keep + len(middle)
        # somatic mutations (antibodies), never in the anchor codons or making a stop
        shm = rates[made[locus] % len(rates)] if locus.startswith("IG") else 0.0
        s = list(seq)
        protected = set(range(va, va + 3)) | set(range(j_start + ja - j_from, j_start + ja - j_from + 3))
        targets = [i for i in list(range(0, v_end)) + list(range(j_start, len(s))) if i not in protected]
        for i in rng.sample(targets, int(round(shm * len(targets)))):
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
        seq = "".join(s)
        aa = translate(seq)
        if productive and "*" in aa:
            continue  # redraw: a stop codon would make it non-productive
        junction = seq[va : j_start + ja - j_from + 3]
        if productive and (len(junction) % 3 or "*" in translate(junction)):
            continue
        k += 1
        made[locus] += 1
        sid = f"sim{k:05d}_{locus}"
        vt = same_as(vs, vn, vseq[:v_keep])
        jt = same_as(js, jn, jseq[j_from:])
        fasta.append(f">{sid}\n{seq}")
        truth.append(f"{sid}\t{locus}\t{','.join(vt)}\t{dn}\t{','.join(jt)}\t{junction}\t{'T' if productive else 'F'}\t{shm}")
    (out / "simulated.fasta").write_text("\n".join(fasta) + "\n")
    (out / "truth.tsv").write_text("\n".join(truth) + "\n")
    print(f"{k} sequences in {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
