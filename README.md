# receptorview

BCR and TCR V(D)J annotation for human, and mouse antibodies, that runs entirely in the browser (Rust → WebAssembly).
Paste sequences or drop files (FASTA, CSV/TSV, Excel, AIRR TSV/Parquet, Sanger .ab1);
sequences never leave the page. Version 0.1 (alpha).

![Paired antibodies and TCRs in the list, one receptor's chains side by side](docs/screenshots/overview.png)

| Alignment to germline | Curation | Mutations |
|---|---|---|
| ![Codon-aligned read and germline with IMGT numbering, regions and mutations](docs/screenshots/alignment.png) | ![Status, note, locus, productivity and end choices per chain](docs/screenshots/curation.png) | ![Somatic mutations by region](docs/screenshots/mutations.png) |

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
- **Workspace:** a full-window layout with a list of sequences on the left (filter, sort by
  any column, move with ↑/↓, expand to all columns) and the selected sequence's details on
  the right.
- **Receptors:** chains are paired into receptors (heavy + light, β + α, δ + γ) by
  `cell_id`, by `clone_id`, by matching names (`mAb7_HC` / `mAb7_LC`, `x-VH` / `x-VL`) or,
  as a suggestion to check, by being next to each other in the input. Each receptor says
  why its chains are together; pairs can be confirmed, split or changed by hand. Both
  chains are shown side by side, the 3D model uses the pair, and paired chains share a
  `cell_id` in the AIRR export.
- **Inputs:** FASTA or bare sequences; CSV/TSV/Excel tables (the sequence and ID
  columns are found by name or content); AIRR TSV/Parquet with `cell_id`/`clone_id`;
  Sanger `.ab1` traces (the instrument's base calls, no QC).
- **Loci:** each locus has its own colour. Click a locus in the bar to switch it off
  (for example TCR genes when you only have antibodies); its genes are then not searched.
- **Germline versions:** pick a species and a version of its germline set (latest by
  default). Versions follow the OGRDB set releases; results and exports name the version
  used, e.g. “Human 20260527”. The TCR genes (KI database, which publishes no versions)
  are recorded by download date.
- **Calls in your file:** an AIRR table's own `v_call`, `d_call` and `j_call` are kept and
  compared with receptorview's; differences are marked ≠ and can be filtered, and the AIRR
  export has both. receptorview's own calls are used for everything else.
- **Colour by:** the amino acids in the alignment can be coloured by **likelihood**,
  hydrophobicity or charge instead of by mutation. Likelihood comes from an antibody
  (AbLang2) or TCR (TCRLang) language model that runs in your browser: residues the model
  finds unlikely where they sit stand out, which is a quick way to spot suspect mutations
  or sequencing errors. The model is downloaded once (57 MB) and kept in the browser;
  paired chains are scored together.
- **Curation:** mark receptors reviewed, flagged or excluded (keys r, f, x, u), add notes,
  correct the locus or productivity, and choose other alleles. The sequence itself is
  edited in the alignment: click a base to fix or delete it, or to trim the read from
  there to the end (trimmed bases stay visible, struck through); click a base filled in
  from germline to stop filling that end. The read is annotated again each time, and
  the original is kept. Export → Curated AIRR TSV leaves out excluded chains and adds your status,
  notes and changes; Change log lists every change with its time.
- **Projects:** your sequences, chosen alleles, pairs and settings are kept in the
  browser and come back when you reopen the page. Project → Save project file downloads
  them as one `.receptorview.json` file to open later or pass on.
- **Exports:** AIRR rearrangement TSV (with `cell_id`/`clone_id`), completed FASTA, JSON.
- **Constant region and isotype:** reads that run past J are aligned to the constant genes
  (CH1 / C exon 1) and reported as IgM, IgD, IgG1–4, IgA1/2, IgE, κ, λ or TRAC/TRBC/TRGC/
  TRDC, with AIRR `c_call`. Unresolved subclasses are shown as e.g. “IgG (IgG1/IgG3)”.
- **Adapters and primers:** the 10x/SMART TSO, Illumina TruSeq, P5/P7, Nextera and
  poly-A/T in the leftover 5′/3′ ends are named in the notes and the alignment.
- **Germline sets:** built in are human (IG and TR) and mouse C57BL/6 or BALB/c (IG only);
  the choice is remembered. Or upload your own FASTA (allele names like `IGHV1-2*02`,
  `TRBJ2-7*01`, `IGHG1`, `TRAC`; IMGT-style headers and gaps are fine) or a receptorview
  TSV, for another species, a personal genotype or a newer OGRDB release. The set in use is
  named in every result and export.
- **Protein input:** V and J calls by aligning to the translated germline genes, numbering, regions, amino-acid mutations from germline, the germline-reverted protein and developability. No D gene, and alleles that differ only by silent changes come out as equally good.
- **Short reads:** any ~100 bp window of a V(D)J is annotated. The read is completed from
  the assigned germlines, that sequence is numbered, and results are mapped back onto the
  read; residues taken from germline are counted and shown faded.
- **3D structure:** the Fv (antibody), a single VH (nanobody model) or a paired TCR is
  predicted in the browser with [ImmuneBuilder](https://github.com/oxpig/ImmuneBuilder)
  models run by ONNX Runtime Web, and shown with 3Dmol.js. The partner chain is taken
  from `cell_id` / `clone_id` or chosen. Regions are coloured, germline-filled residues
  faded; residues can be selected from the sequence or the model; mutations, Vernier
  residues and liabilities can be overlaid. Exports: PDB (antibody numbering) and PNG.
  Each model (20 MB) is downloaded on first use and cached in the browser until you delete
  it. Predictions are single, unrefined models.

## Benchmark against IgBLAST

2000 simulated human rearrangements (IGH, IGK, IGL, TRA, TRB), from the built-in germline
set: random V/D/J alleles, trimmed ends, N additions, somatic mutations of 0–15 % in
antibody V and J, and about 10 % out of frame. IgBLAST 1.22 (bioconda) got databases built
from the same germline set, so both tools choose among the same alleles, and was told
which sequences are antibodies and which TCRs; receptorview was not.

![Accuracy of receptorview and IgBLAST on simulated rearrangements, overall and by mutation rate](docs/benchmark.png)

| Correct (2000 sequences) | receptorview | IgBLAST |
|---|---:|---:|
| V gene | 100.0% | 100.0% |
| J gene | 99.9% | 99.8% |
| D gene | 93.8% | 93.7% |
| Junction, exact to the base | 99.8% | 99.9% |
| Productive | 100.0% | 99.9% |

Gene calls count as right when the first allele named belongs to a true gene (alleles
identical over the simulated part are ties). Both tools are equally accurate here; IgBLAST
is faster (33 s against 55 s for the 2000 sequences, one thread each). Simulated data
are kinder than real reads: no sequencing errors, no indels, no novel alleles. Rerun with
`bench/run.sh <work dir> [n] [seed]` (needs igblast and matplotlib).

## Run it locally

Install [pixi](https://pixi.sh) (`brew install pixi` on macOS), then:

```sh
pixi run serve            # builds WASM + vendored JS, serves http://localhost:8000
pixi run test             # Rust unit and end-to-end tests
pixi run -e models models # optional: export the 3D structure models to web/models
```

`pixi run vendor` (part of `serve`) installs the pinned browser libraries from
`tools/package-lock.json` and copies them into `web/vendor/`. The models task downloads
the pinned ImmuneBuilder source and weights (about 180 MB) and exports ONNX files;
without it the site works but the 3D card is disabled. Both outputs are gitignored and
built in CI.

pixi installs Rust, the wasm32 target, wasm-pack and Python into `.pixi/`, so nothing
is installed system-wide.

## Layout

| Path | What |
| --- | --- |
| `src/align.rs` | Smith–Waterman with affine gaps |
| `src/refs.rs` | Embedded germlines, k-mer index, V/J anchors |
| `src/annotate/` | The pipeline: orientation, gene assignment (`assign.rs`), numbering, mutations, germline completion and isotype (`complete.rs`) |
| `src/props.rs` | Physicochemical properties and liability motifs |
| `src/input.rs`, `src/formats.rs` | Pasted text and files → records: FASTA, CSV/TSV, Excel (calamine), ABIF `.ab1` |
| `src/view.rs` | What the page draws: table rows, pairs, alignment cells, region strip, hydropathy, sequence list |
| `src/structure.rs` | 3D: chains and model to use, PDB writer |
| `src/export.rs` | AIRR TSV and completed FASTA |
| `src/session.rs`, `src/lib.rs` | The page's state (input, allele choices, results) and the WASM API |
| `web/` | Static site: `app.js` (events and HTML only), `worker.js` (runs the WASM), `structure.js` + `structure-worker.js` (3Dmol viewer, ImmuneBuilder on onnxruntime-web) |
| `tools/` | Pinned npm packages and `vendor.mjs`, which fills `web/vendor/` (hyparquet, onnxruntime-web, 3Dmol.js) |
| `scripts/export_models.py` | ImmuneBuilder → ONNX export (atom building inside the graph), parity-checked against PyTorch |
| `web/refs/` | Germline set versions: `manifest.json` and the parts they are built from (OGRDB releases, KI TCR downloads, Ensembl genes) |
| `data/references/*.tsv` | Latest version of each built-in germline set (human, mouse_c57bl6, mouse_balbc), built into the app; regenerate everything with `python scripts/fetch_refs.py`. Columns: locus, segment, allele, functional (1/0/?), sequence; the same format loads as a custom reference |
| `src/adapters.rs` | Adapter / primer / poly-A recognition in read ends |

## How it works

1. Pick the strand with more 10-mer hits to the V references, then align the top 40
   V candidates with Smith–Waterman.
2. Align J downstream of V and D (IGH/TRB/TRD) in between, then trim weak alignment ends.
3. Translate in the V frame and number the protein with immunum, restricted to the
   locus of the V call. Regions and IMGT positions map back to nucleotides by codon.

## References

- IG: [OGRDB / AIRR Community](https://ogrdb.airr-community.org) human germline sets
  (CC BY 4.0), including IGHC for the heavy-chain constant genes.
- IGKC, IGLC1/2/3/7, TRAC, TRBC1/2, TRGC1/2, TRDC: [Ensembl](https://www.ensembl.org)
  GRCh38 canonical transcripts (first 450 nt of the coding sequence).
- TR: [Karolinska Institutet human TCR database](https://gkhlab.gitlab.io/tcr/).
  Corcoran et al., *Immunity* 2023. The authors ask that academic users cite the paper
  and that other users contact them.
- Mouse IG: OGRDB / AIRR-C mouse sets (CC BY 4.0): C57BL/6 IGH, C57BL/6J IGKV/IGLV,
  BALB/c IGH, BALB/c/ByJ IGKV/IGLV, IGKJ/IGLJ for all strains. They use OGRDB's own allele
  labels (e.g. `IGHV-SDOY`), not IMGT names. Constant genes: Ensembl GRCm39 (C57BL/6J) for
  both strains; Ighg2c is reported as IgG2a/c, since BALB/c IgG2a is its allelic form and
  not in GRCm39. There is no community mouse TCR set, so mouse has no TR genes.

- 3D: ImmuneBuilder (Abanades et al., *Commun. Biol.* 2023; code BSD-3, weights
  CC BY 4.0, Zenodo 7258553 and 10892159), [ONNX Runtime Web](https://onnxruntime.ai)
  (MIT), [3Dmol.js](https://3dmol.org) (BSD-3).

The bundled examples are synthetic rearrangements built from these germlines.

## Licence

The receptorview code is MIT licensed (see [LICENSE](LICENSE)). The bundled germline
sequences and model weights keep their own terms, listed under References above: OGRDB /
AIRR-C sets and ImmuneBuilder weights are CC BY 4.0, Ensembl data is unrestricted, and the
KI TCR database asks non-academic users to contact its authors.
