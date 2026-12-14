# receptorview

Human BCR and TCR V(D)J annotation that runs entirely in the browser (Rust → WebAssembly).
Paste sequences or drop files (FASTA, CSV/TSV, Excel, AIRR TSV/Parquet, Sanger .ab1);
sequences never leave the page.

## What it does

- **Gene assignment:** V, D and J alleles with % identity and equally scoring alleles,
  for IGH/IGK/IGL and TRA/TRB/TRG/TRD. Accepts either strand (reverse-complemented
  automatically). Pick another allele from the dropdown on a gene name and the
  sequence is re-annotated against it.
- **Numbering and regions:** FR1–4 and CDR1–3 with IMGT, Kabat, Chothia, Martin or AHo
  numbering (via [immunum](https://github.com/ENPICOM/immunum)). The junction and CDR3
  always follow IMGT, as in AIRR.
- **Productivity:** V–J frame, stop codons, conserved Cys104 and Trp/Phe118.
- **Nucleotide and amino-acid alignment to germline** in one view. Replacement and
  silent mutations are highlighted.
- **Somatic hypermutation:** V mutation frequency (nt and aa), R/S counts in CDRs vs FRs,
  indels, and a per-mutation table with IMGT positions.
- **Completed sequence:** reads truncated at the 5′ or 3′ end (e.g. 10x) are filled in
  from the assigned germline, from codon 1 of FR1 to the end of J, and can be downloaded
  as FASTA (nt + aa).
- **Germline-reverted sequence:** V/D/J replaced by germline, N nucleotides kept.
- **Developability (sequence-based heuristics):** pI, charge at pH 7.4, GRAVY, MW, ε280,
  a hydropathy plot, and liability motifs (N-glycosylation, deamidation, isomerization,
  DP cleavage, unpaired Cys, Met/Trp in CDRs).
- **Vernier residues** (Foote & Winter, via Kabat numbering) are underlined for antibody
  chains; changed ones are listed with the mutations.
- **Views:** a table with one detail card, all cards, or pairs. Pairs group chains by
  `cell_id` (or `clone_id`) from AIRR or other tables.
- **Inputs:** FASTA or bare sequences; CSV/TSV/Excel tables (the sequence and ID
  columns are found by name or content); AIRR TSV/Parquet with `cell_id`/`clone_id`;
  Sanger `.ab1` traces (the instrument's base calls, no QC).
- **Exports:** AIRR rearrangement TSV (with `cell_id`/`clone_id`), completed FASTA, JSON.
- **Protein input:** numbering, regions and developability only (no gene calls).

## Run it locally

Install [pixi](https://pixi.sh) (`brew install pixi` on macOS), then:

```sh
pixi run serve      # builds the WASM package and serves http://localhost:8000
pixi run test       # Rust unit and end-to-end tests
```

pixi installs Rust, the wasm32 target, wasm-pack and Python into `.pixi/`, so nothing
is installed system-wide.

## Layout

| Path | What |
| --- | --- |
| `src/align.rs` | Smith–Waterman with affine gaps |
| `src/refs.rs` | Embedded germlines, k-mer index, V/J anchors |
| `src/annotate.rs` | The pipeline: orientation, V(D)J, numbering, mutations, completion |
| `src/props.rs` | Physicochemical properties and liability motifs |
| `src/formats.rs` | Excel (calamine) and ABIF `.ab1` readers |
| `web/` | Static site (`app.js` UI, `input.js` file/table parsing, `worker.js` runs the WASM in a Web Worker) |
| `web/vendor/hyparquet.js` | Bundled [hyparquet](https://github.com/hyparam/hyparquet) + compressors (MIT) for Parquet |
| `data/human_refs.tsv` | Germline references, regenerate with `python scripts/fetch_refs.py` |

## How it works

1. Pick the strand with more 10-mer hits to the V references, then align the top 40
   V candidates with Smith–Waterman.
2. Align J downstream of V and D (IGH/TRB/TRD) in between, then trim weak alignment ends.
3. Translate in the V frame and number the protein with immunum, restricted to the
   locus of the V call. Regions and IMGT positions map back to nucleotides by codon.

## References

- IG: [OGRDB / AIRR Community](https://ogrdb.airr-community.org) human germline sets
  (CC BY 4.0).
- TR: [Karolinska Institutet human TCR database](https://gkhlab.gitlab.io/tcr/).
  Corcoran et al., *Immunity* 2023. The authors ask that academic users cite the paper
  and that other users contact them.

The bundled examples are synthetic rearrangements built from these germlines.
