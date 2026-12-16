#!/usr/bin/env bash
# Benchmark receptorview against IgBLAST on simulated rearrangements (see bench/README.md).
# Needs: igblastn + makeigblastdb (bioconda igblast), python with matplotlib, cargo.
#   bench/run.sh <work dir> [n sequences] [seed]
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
work=$1; n=${2:-14000}; seed=${3:-1}
mkdir -p "$work/db"
(cd "$here" && cargo run -q --release --example germline -- human > "$work/human.tsv")
python "$here/bench/simulate.py" "$work/human.tsv" "$n" "$work" "$seed"
python "$here/bench/igblast_db.py" "$work/human.tsv" "$work/db"
for f in "$work"/db/*.fasta; do makeigblastdb -in "$f" -dbtype nucl -parse_seqids -out "${f%.fasta}" > /dev/null; done
# IgBLAST is told which sequences are antibodies and which TCRs; receptorview is not
python - "$work" <<'PY'
import sys
w = sys.argv[1]
recs = open(f"{w}/simulated.fasta").read().split(">")[1:]
for k, tag in (("ig", "_IG"), ("tr", "_TR")):
    open(f"{w}/{k}.fasta", "w").write("".join(">" + r for r in recs if tag in r.split("\n")[0]))
PY
t0=$(date +%s.%N)
for k in ig tr; do
  type=$([ $k = ig ] && echo Ig || echo TCR)
  igblastn -query "$work/$k.fasta" -germline_db_V "$work/db/${k}_V" -germline_db_D "$work/db/${k}_D" -germline_db_J "$work/db/${k}_J" \
    -auxiliary_data "$work/db/receptorview_gl.aux" -organism human -ig_seqtype $type -domain_system imgt -outfmt 19 -num_threads 1 \
    -out "$work/igblast_$k.tsv"
done
t1=$(date +%s.%N)
(cd "$here" && cargo run -q --release --example annotate -- "$work/simulated.fasta" imgt > "$work/receptorview.tsv")
t2=$(date +%s.%N)
echo "IgBLAST: $(echo "$t1 - $t0" | bc) s · receptorview: $(echo "$t2 - $t1" | bc) s (one thread each)" | tee "$work/timing.txt"
python "$here/bench/compare.py" "$work/truth.tsv" "$work/receptorview.tsv" "$work/igblast_ig.tsv" "$work/igblast_tr.tsv" "$here/docs/benchmark.png" "$work/results.md"
