# AGENTS.md: receptorview working notes

Notes for agents (and humans) picking up this project: conventions, decisions, every idea
raised so far, and the plan for the next session. Keep this file current.

## What this is

receptorview annotates human BCR and TCR sequences entirely in the browser (Rust → WASM,
static site for GitHub Pages). It is meant as a modern, private alternative to IgBLAST and
IMGT/V-QUEST, built on community references: OGRDB / AIRR-C for IG, and the Karolinska
Institutet (KI) TCR database for TR. Numbering comes from immunum. It does not use IMGT
references.

## Conventions

- **Commits:** small and atomic, each building and passing tests. Author
  `Claude <noreply@anthropic.com>`, set in the repo-local git config. End each message with
  the Co-Authored-By trailer.
- **`post.md`** is the user's blog post and wish list. Never edit or commit it.
- **Shared folder:** the project folder is shared with the user's Mac. From a Linux
  container, never run `pixi install` or `pixi run` inside the project; that would replace
  the Mac's `.pixi` environment. Instead:
  - copy `pixi.toml` and `pixi.lock` to a scratch directory and `pixi install` there;
  - activate with `eval "$(pixi shell-hook --manifest-path <scratch>/pixi.toml)"`;
  - set `CARGO_TARGET_DIR` to a scratch path.
- **Testing:** use synthetic rearrangements built from the bundled germlines
  (`tests/synthetic.rs`). Check the UI in headless Chromium (Playwright). Chromium's runtime
  libraries can come from a scratch conda-forge environment through `LD_LIBRARY_PATH` and
  `FONTCONFIG_PATH`.
- **No North numbering:** immunum doesn't provide it (decision, 2026-12-14).

## Done (on `main`, not pushed)

- **Input:**
  - Paste text, or drop or open several files: FASTA, CSV/TSV, Excel (calamine in WASM),
    AIRR TSV/Parquet (vendored hyparquet bundle) and Sanger `.ab1` (the instrument's own
    base calls, no QC).
  - Detects nucleotide vs protein and the strand.
  - Finds the sequence and ID columns by name or content; keeps `cell_id` / `clone_id`.
- **Gene calls:**
  - V/D/J with identity, tied alleles and 30 ranked alternatives.
  - Per-sequence germline picker that re-annotates against the chosen allele.
  - Near-best V alleles are re-ranked on their common query span, so ties are reported
    honestly.
  - V calls from fewer than 60 aligned nt are flagged as uncertain.
- **Numbering:** IMGT, Kabat, Chothia, Martin or AHo (immunum). Junction and CDR3 are always
  IMGT, as in AIRR.
- **Fragments:** the germline-completed V(D)J is numbered, and results are mapped back onto
  the read. Any 100 bp window works (tested in `sliding_100bp_windows`). Germline-filled
  residues are counted (`junction_filled`, `Completion.filled`) and faded in the
  completed-sequence card.
- **Productivity:** frame, stop codons, conserved Cys104 and Trp/Phe118.
- **Alignment view:** codon-aligned nucleotides and amino acids for read and germline, with
  replacement/silent/indel colouring, regions, gene track and Vernier underlines.
- **Somatic hypermutation:** frequency in nt and aa; replacement/silent counts in CDRs vs
  FRs; indels; a mutation table; Vernier residues changed from germline.
- **Completion (10x truncation):** germline fills only bases the read really lacks;
  mismatched end bases are kept.
- **Germline-reverted sequence.**
- **Developability:** pI, charge, GRAVY, MW, ε280, a hydropathy plot, and liability motifs.
- **Views:** table, all cards, and pairs (grouped by cell or clone).
- **Exports:** AIRR TSV (plus `cell_id`, `clone_id`, `completed_sequence`), completed FASTA,
  JSON.
- **CI:** GitHub Pages workflow (test, build WASM, deploy). Not run yet: there is no remote.

## Ideas raised so far (status)

| Idea | Status |
| --- | --- |
| Paste / drag-drop FASTA, nt + aa side by side | done |
| FR/CDR regions, germline mutations, SHM, mutation frequency | done |
| Hydrophobicity, developability issues | done (sequence heuristics) |
| 10x truncation → download corrected sequence | done |
| Excel, CSV, Sanger traces | done |
| Table ↔ card view | done |
| IMGT default, Kabat etc. via immunum; North | done; North dropped |
| Swap germline gene via dropdown | done |
| AIRR TSV/Parquet with `cell_id` / `clone_id` pairing | done |
| Vernier residues | done |
| Short reads: 100 bp from anywhere still annotated, back-filled from germline | done |
| **Label germline-filled bases in the alignment viewer** (e.g. the “+1 nt 5′”) | **todo, first** |
| **C genes: detect and report constant region / isotype** | **todo** |
| **Trailing adapters / primers / C after J handled and reported** | **todo** |
| **Swappable reference sets** (human only for now) | **todo** |
| In-browser 3D structure (predict, view, select residues, export PDB/PNG) | done |
| GitHub repo + Pages deployment | todo (ask first) |

## Plan for next session

1. **Show filled bases in the alignment viewer.** Today the batch table says “+1 nt 5′”, but
   the alignment shows only the read.
   - Prepend and append the germline-filled bases as extra columns: query row shows them
     faded or lowercase, labelled “from germline”; the germline row shows the bases.
   - Give them their own segment code (e.g. `s: 'f'`) in `Annotation.alignment`, or build
     the columns in JS from `completed.added_5prime` / `added_3prime`.
   - Number them, so the numbering row starts at IMGT 1 even when the read doesn't.
   - Same in the protein view and the region strip, which should show the full domain with
     the read-covered part highlighted.
2. **C genes and the 3′ remainder.**
   - **References, no IMGT:**
     - IGH constants: OGRDB germline set `IGHC` (Homo sapiens, G00090), 169 alleles with
       spliced `coding_sequence`, CC BY 4.0. Fetch it like the other OGRDB sets in
       `scripts/fetch_refs.py`.
     - IGKC, IGLC1/2/3/7, TRAC, TRBC1/2, TRDC, TRGC1/2: Ensembl GRCh38 canonical-transcript
       CDS via REST (`/lookup/symbol/homo_sapiens/<gene>` → `canonical_transcript` →
       `/sequence/id/<tx>?type=cds`). Ensembl data is unrestricted. The lookup works (TRAC
       → ENST00000611116); the CDS download is **not yet verified**.
   - **Pipeline:** after J, locally align `q[j.q_end..]` against the C genes of the locus
     (5′ part, CH1 / C exon 1). Report the C call, isotype/subclass (IgG1, IgA2, IgM, κ, λ,
     TRBC1 …), identity and query range. Add an AIRR `c_call` and alignment track segment
     `C`.
   - **Adapters / primers:** classify leftover 5′/3′ flanks. Check them against a small
     table of common adapters (10x TSO `AAGCAGTGGTATCAACGCAGAGTACATGGG`, Illumina TruSeq /
     Nextera, poly-A) and report “trailing adapter (TSO), 30 nt”. They're already excluded
     from the completed sequence.
3. **Swappable references.**
   - **Data:** move to `data/references/<id>.tsv` with an index (id, name, species,
     sources, licences, version/date). Add segment type `C`. Keep human embedded as the
     default.
   - **Rust:** `refs()` currently returns `&'static Refs` from a `OnceLock`. Make it
     swappable: e.g. `RwLock<&'static Refs>`, leaking each newly loaded set; swaps are
     rare. Add a wasm export `set_reference(tsv_or_fasta)`.
   - **Custom FASTA:** take locus and segment from allele names (`IGHV…`, `TRBJ…`,
     constants `IGHG1`, `IGKC`, `TRAC`). `IGHD` + digit is a D segment; bare `IGHD` is the
     constant.
   - **UI:** a reference dropdown in the header (replacing the locus pills) plus “load
     custom reference”. Show the active reference in results and exports.
   - **Later:** mouse IG from OGRDB (strain-specific sets exist); no non-IMGT mouse TR
     source is known.
4. **3D structure (ImmuneBuilder in the browser).** Validated so far:
   - `scripts/export_models.py` exports ABodyBuilder2 model 1, NanoBodyBuilder2 model 1
     and TCRBuilder2+ model 3 to ONNX, **with atom building in the graph**. Inputs:
     `node_features [N,23]`, `aatype [N]`. Output: atom14 `[N,14,3]`, NaN for absent atoms.
   - Each model is 20 MB. Full-atom output matches PyTorch to about 1e-5 Å.
   - Trastuzumab Fv vs crystal 1N8Z: **0.47 Å CA RMSD** (VH 0.42, VL 0.29). Probably in the
     training set, so this checks the port, not accuracy on new antibodies.
   - Native CPU: about 0.3–0.6 s per Fv.
   - Encoding: one-hot of 20 amino acids + unknown, plus a 2-class chain flag. Chain order
     H then L (TCR: β then α). Use the numbered domain only: `completed.domain_start..end`
     of the germline-completed protein, so fragments can be modelled too, with filled
     residues flagged.
   - Weights: Zenodo 7258553 / 10892159, CC BY 4.0. Code: BSD-3. The script pins
     ImmuneBuilder commit `0df4e2ad82a1aa60f37ea9dae335d1198159ef78`. It currently takes a
     source directory; make it download that commit itself.
   - weights should download user side and be cached in the browser, not bundled with the WASM. The user can delete them to free
     space.

   **Status (2026-12-14): done and browser-tested** (headless Chromium + SwiftShader):
   - Trastuzumab Fv: 227 residues, 1.3 s. A lone VH uses the nanobody model. The synthetic
     heavy + κ fragment pair shows its germline-filled residues faded.
   - Strip drag/click selection, Vernier overlay, PDB/PNG download and cache deletion all
     work, with no console errors.
   - Gotcha: ImmuneBuilder's glycine atom list repeats "CA" as the CB placeholder; the PDB
     writer must skip repeats.
   - Still open: γδ TCRs (TCRBuilder2+ is αβ-only, a warning is shown); fp16/int8 weights;
     the ensemble for error estimates; the 3D card is not tested on mobile/touch (drag uses
     mouse events only).

   Original 3D plan, for reference:
   Remaining 3D work (original plan):
   - **Build assets, kept out of git:**
     - `pixi run models`: a pixi feature environment with pytorch, onnx and onnxruntime
       (osx-arm64, linux-64, linux-aarch64), writing `web/models/*.onnx` and
       `models.json`.
     - `pixi run vendor`: `tools/package.json` + lockfile for onnxruntime-web 1.31.1
       (`ort.wasm.min.mjs`, `ort-wasm-simd-threaded.{mjs,wasm}` 15 MB), 3dmol 3.0.0
       (`3Dmol-min.js`) and the hyparquet bundle (currently committed; move it into this
       task). Copy into `web/vendor/` and gitignore it.
     - CI runs both before deploying. Pages can't set COOP/COEP headers, so onnxruntime
       runs single-threaded.
   - **Runtime:** a module worker for onnxruntime-web, loading the model only on demand and
     caching it with the Cache API.
   - **Partner chain:** taken automatically from the pairs grouping (same `cell_id`), or
     chosen in a dropdown. A lone VH can use the nanobody model, with a warning.
   - **Viewer (3Dmol):** cartoon coloured by region (CDR colours as in the UI); chains H/L;
     germline-filled residues faded; a clickable or drag-selectable sequence strip that
     highlights residues; Vernier / liabilities / mutations as optional overlays.
   - **Exports:** PDB (atom14 → PDB with `residue_atoms` names from `models.json`; note it
     is **unrefined**, as there is no OpenMM in the browser, and a single model, so no
     ensemble error estimate) and PNG (`viewer.pngURI()`).
   - **Later:** fp16 or int8 weights to shrink downloads; the 4-model ensemble for
     per-residue error, if size allows.
5. **Deployment:** create the GitHub repo, push `main`, set Pages source to “GitHub
   Actions”. Ask the user before any of this.

## Known caveats / open questions

- **KI TCR licence:** the KI TCR site asks non-academic users to contact the authors. Making
  that data public on Pages is the user's call.
- **AIRR export:** `sequence_alignment`, `germline_alignment` and the CIGAR columns are
  empty.
- **D calls are weak:** at least 5 matching nt is enough.
- **Unpaired-cysteine flag:** also fires for germline cysteines (e.g. TRBV20-1 Cys13).
- **Bundle size:** the WASM grew to 1.9 MB with calamine. It could be split so the Excel
  reader loads lazily.
- **Speed:** about 14 ms per sequence. Large AIRR files are chunked with progress, but there
  is no streaming or virtualised table yet.
- **`post.md`** mentions North (dropped) and doesn't mention SHM, reversion, liabilities or
  AIRR export. Immunum's numbering consensus is built from IMGT/GENE-DB germlines, while
  the gene calls use no IMGT references. The user will update the post.
