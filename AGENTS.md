# AGENTS.md: receptorview working notes

Notes for agents (and humans) picking up this project: conventions, decisions, every idea
raised so far, and the plan for the next session. Keep this file current.

## What this is

receptorview annotates human BCR and TCR sequences entirely in the browser (Rust → WASM,
static site for GitHub Pages). It is meant as a modern, private alternative to IgBLAST and
IMGT/V-QUEST, built on community references: OGRDB / AIRR-C for IG, and the Karolinska
Institutet (KI) TCR database for TR. Numbering comes from immunum. It does not use IMGT
references.

## Direction (decided 2026-12-15)

receptorview moves toward **curation**, not repertoire analysis: check a set of antibody or
TCR sequences, correct gene calls, fix residues, and download a curated AIRR file.
- **Paired chains first:** a receptor (heavy+light, β+α) is the unit of work, not a chain.
- **Desktop first:** a full-window app (bar, list, detail panes). Phones are not a target;
  below 800 px the panes just stack.
- Close the gaps against V-QUEST / IgBLAST / ANARCI: germline V/J calls from protein,
  junction analysis (N/P/D, trimming), a batch summary.

## Conventions

- **Commits:** small and atomic, each building and passing tests. Agents commit with the
  author set in the repo-local git config and end each message with a Co-Authored-By
  trailer.
- **Keyboard and screen readers:** the arrow keys (and Home/End) move through the list only
  while the list (`#batch-table`, a focusable `role="grid"`) has focus; elsewhere they scroll
  as usual. Single-key shortcuts (j/k, r/f/x/u, b) work anywhere except in fields and can be
  switched off in About (`receptorview-single-keys`; WCAG 2.1.4, speech input). Rows carry
  `aria-selected`/`aria-rowindex`, the table `aria-rowcount` and `aria-activedescendant`
  (rows are virtual, so only when the row is drawn), and every move is read out through the
  `#announce` live region ("name, 2 of 10"). Don't take keys away from the page again.
- **Alpha:** the page says so (badge in the bar, note in About). Results, project files
  and exports can still change.
- **`post.md`** (not in the repo) is the maintainer's own draft and wish list. Never edit
  or commit it.
- **Shared folder:** a checkout may be shared between operating systems (e.g. a macOS host
  and a Linux container). Then never run `pixi install` or `pixi run` inside the project
  from the other system; that would replace the host's `.pixi` environment. Instead:
  - copy `pixi.toml` and `pixi.lock` to a scratch directory and `pixi install` there;
  - activate with `eval "$(pixi shell-hook --manifest-path <scratch>/pixi.toml)"`;
  - set `CARGO_TARGET_DIR` to a scratch path.
- **Testing:** use synthetic rearrangements built from the bundled germlines
  (`tests/synthetic.rs`). Check the UI in headless Chromium (Playwright). Chromium's runtime
  libraries can come from a scratch conda-forge environment through `LD_LIBRARY_PATH` and
  `FONTCONFIG_PATH`.
- **Translation is checked against Biopython:** `tests/translate.rs` runs `seq::translate`
  over `tests/data/translate_biopython.tsv` (4718 cases: every codon over ACGTU/N and the
  IUPAC codes, lowercase, random sequences in all frames). `scripts/translate_cases.py`
  makes it; it needs Biopython, which the project environment doesn't have, so run it from
  a scratch environment. Ambiguous codons give an amino acid when every reading agrees
  (GCN → A, TAR → *), as in Biopython; where Biopython writes B/Z/J we write X on purpose.
- **No North numbering:** immunum doesn't provide it (decision, 2026-12-14).

## Done

- **Input:**
  - Paste text, or drop or open several files: FASTA, FASTQ, CSV/TSV, Excel (calamine in
    WASM), AIRR TSV/Parquet (vendored hyparquet bundle) and Sanger `.ab1` (the instrument's
    own base calls). Any of them gzipped (`.gz`, unpacked in the page by
    `DecompressionStream`).
  - **Base quality** (`src/quality.rs`): FASTQ (Phred+33) and the trace's `PCON` give
    `Record.quality`. Opened reads with quality show as FASTQ in the text box, so editing it
    keeps the scores; projects (and so undo) store them as Phred+33. Low-quality read ends
    (outside the best stretch of `Q − 20`, Mott-style at Q20) are cut from the completed
    sequence like a user's cut and germline fills in (`Completion.low_quality_5/3`); "Keep"
    sets `Ends.keep_low_quality`. Bases below Q20 are faded in the alignment, every read
    base's tooltip gives its Q, mutations carry the score (Q column, note when some sit on
    low-quality bases). Gene calls still use the whole read. Fixed bases get
    `quality::FIXED`; `Curation.reversed` says the fixed sequence runs against the record.
    No read merging (R1/R2), UMIs or consensus: that is repertoire preprocessing, out of
    scope.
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
  Rows hold as many whole codons as fit the card (`alnPer` in app.js measures a hidden
  copy of the card; a ResizeObserver on the detail pane re-flows them when the window,
  the splitter or the List button changes its width). Protein input uses the same width.
  The region track follows the chosen scheme, but the CDR3 shown and exported is always
  IMGT's (AIRR). With another scheme, residues in only one of the two CDR3s are hatched,
  with a tooltip and a legend entry (`cdr3_differs` in view.rs; `Annotation.cdr3_imgt`).
  For heavy chains under Kabat/Chothia that is the two residues before Kabat 95.
- **Somatic hypermutation:** frequency in nt and aa; replacement/silent counts in CDRs vs
  FRs; indels; a mutation table; Vernier residues changed from germline.
- **Completion (10x truncation):** germline fills only bases the read really lacks;
  mismatched end bases are kept.
- **Germline-reverted sequence:** the whole V(D)J (germline V before and J after the read).
- **Developability:** pI, charge, GRAVY, MW, ε280, a hydropathy plot, and liability motifs.
- **Receptors (pairing):** `src/pairing.rs` groups chains into receptors: manual choice,
  then `cell_id`, then a `clone_id` with one chain of each type, then names without their
  chain marker (`mAb7_HC`/`mAb7_LC`, `x-VH`/`x-VL`, `x heavy`/`x kappa`; first word of the
  id), then neighbours in the input (a suggestion, shown as “check”). Cells with more
  chains keep the productive ones as the pair and list the rest. The list shows receptors
  (or chains); in the receptor view the detail shows both chains side by side (in the chain
  view only the chain clicked, its status and downloads for it alone, 3D alone by default,
  "→ Partner" to open its partner and "Show as pair" to switch to the receptor view), with a partner picker, “keep
  alone”, “back to automatic” and “Confirm pair”. Pairs share a `cell_id` in the AIRR
  export (the receptor's name when the input had none).
- **App shell:** full-window layout: Mac-style toolbar (Open, Save, Input │ Undo, Redo, Clear session │ Germline popup with set, version and
  loci │ Numbering │ Export, About),
  a resizable list pane (filter, status filter, sortable columns, Expand for all columns,
  ↑/↓ and Home/End while the list has focus, j/k anywhere; the List button at the left of the bar or b hides it like a sidebar,
  remembered in localStorage, and ↑/↓ still move while it is hidden; then the bar shows
  Previous / Next with the position, `move()` and `showListPos()` in app.js; when the selection leaves a filtered list, e.g. marked reviewed under "To review", `listAnchor` keeps its place, so Next goes to the item that took it) and a detail pane that scrolls on its own. The input card is the
  start screen and comes back with the Input button; files drop anywhere. Germline upload
  and About are `<dialog>`s. Tooltips are drawn by `web/tooltip.js` (glossary texts).
- **Exports:** AIRR TSV (plus `cell_id`, `clone_id`, `completed_sequence`), completed FASTA,
  JSON. The FR/CDR columns follow the chosen scheme, or IMGT with "Regions by IMGT (AIRR
  standard)" in the Export menu (`export_imgt_regions`, localStorage); `region_definition`
  says which. `export::export_regions` cuts them from the read one after another, so they
  always join up into the V(D)J without gaps or overlaps (test `exported_regions_join_up`).
  With IMGT regions the CDR3 is the junction without its anchors (also out of frame, FR4
  then in the J's frame). `junction` is always IMGT; the CDR3 in the page stays IMGT.
- **Constant genes / isotype:** C call after J, isotype (IgG1 … κ, λ, TRBC1), C track in
  the alignment, AIRR `c_call`.
- **Adapters:** TSO, TruSeq, P5/P7, Nextera, poly-A/T named in notes and the alignment.
- **References:** built-in human, mouse C57BL/6 and BALB/c (IG only), or an uploaded
  FASTA/TSV (explained in a panel); the built-in choice is kept in localStorage. Results and
  exports name the reference.
- **3D structure:** ImmuneBuilder (antibody, nanobody, TCR) in a worker; 3Dmol viewer with
  region colours, faded germline-filled residues, selection strip, overlays, PDB/PNG export.
- **Cache busting:** Pages sends `max-age=600` and can't be configured, so CI runs
  `pixi run stamp <sha>` (`scripts/stamp_assets.py`) before the upload. It appends `?v=<sha>` to
  the page's own files (css, js imports, workers, the WASM, credits.json). Vendor, models and
  `refs/` parts are left alone (pinned or checked by hash). New imports of our own files need
  to match its patterns; it fails the build if one stops matching. Locally `scripts/serve.py`
  sends `no-cache`.
- **Assets:** `pixi run vendor` (pinned npm → `web/vendor/`) and `pixi run -e models
  models` (ONNX → `web/models/`); both gitignored and built in CI.
- **CI:** GitHub Pages workflow (test, build WASM, vendor, models; runs only on `v*` tag pushes, never on branches or PRs, so a release = tag push). Live at https://openpaul.github.io/receptorview/.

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
| Label germline-filled bases in the alignment viewer (e.g. the “+1 nt 5′”) | done |
| C genes: detect and report constant region / isotype | done |
| Trailing adapters / primers / C after J handled and reported | done |
| Swappable reference sets (human built in; custom FASTA/TSV) | done |
| In-browser 3D structure (predict, view, select residues, export PDB/PNG) | done |
| GitHub repo + Pages deployment | done |
| Plasmid input: annotate a whole vector, with a plasmid map | idea, a feature of its own (see below) |

## Design notes

- **Rust vs JS:** all logic is in Rust. The worker holds the page's state (`session.rs`:
  records, allele choices, results); `lib.rs` exports functions that return JSON, and
  `worker.js` calls them by name. `view.rs` returns ready-to-draw data (alignment blocks as
  cells with text, class and tooltip); `app.js` only turns it into HTML and handles events.
  JS keeps what needs the browser: files, downloads, localStorage, Parquet (hyparquet),
  onnxruntime-web and 3Dmol.js. Don't add parsing or computation to the JS. Exception: the
  list's sorting and filtering in `app.js` only rearrange rows already on screen.

- **Short reads / filled bases:** the V(D)J is completed from germline, the completed
  protein is numbered, and `Completion.numbering` / `aa_offset` / `filled` map it back to
  the read. The alignment adds the filled bases as faded lower-case columns (built in
  `view.rs` from `completed`), so numbering starts at IMGT 1. The region strip shows the whole domain, with
  partly covered or absent regions hatched.
- **V acceptance:** score ≥ 60 (short reads), and hits under 150 need ≥ 80% identity.
  Unrelated genes align over 35–45 nt at 60–71%; VRC01-like 30% SHM still passes (tests
  `heavily_mutated_v_is_called`, `tests/reference.rs`).
- **C genes:** the first 450 nt of each constant gene (the `ensembl/human_c` part, segment
  `C`). IGHC comes from OGRDB, the rest from the Ensembl canonical CDS (the leading `N` of
  the split codon is stripped). A hit must start within 12 nt of the C gene's 5′ end.
  Isotype labels: `isotype()` in `src/annotate/complete.rs`.
- **Adapters:** `src/adapters.rs` checks the flanks outside V…J/C on both strands (≥ 12
  matching nt, ≥ 85% identity) plus poly-A/T runs of ≥ 10.
- **Germline versions:** `scripts/fetch_refs.py` writes `web/refs/parts/` (one file per
  OGRDB set release, KI TCR download, Ensembl release; never changed once written),
  and `web/refs/manifest.json`. `build.rs` assembles the newest version of each species from
  the parts into `OUT_DIR` for `include_str!` (no merged copy is committed; `cargo run
  --example germline -- human` prints it). A version is the state of a species' OGRDB sets on
  one release date, id YYYYMMDD. Sources without versions (KI TCR) are recorded by
  download date YYYYMMDD; an identical new download keeps the old date. Older versions of
  TCR and constant parts are not available, so all versions share the current ones. The
  page fetches an older version's parts, checks their SHA-256 and passes them to
  `load_version`; `refs::assemble` (src/assemble.rs, shared with build.rs) merges a version's parts. Results and exports record "Human 20260527".
- **Anchors (V Cys104, J Trp/Phe118):** a sixth column of every part, the anchor codon's
  0-based start (decided 2026-12-16). OGRDB alleles take it from their IMGT delineation
  (V `cdr3_start` − 4, J `j_cdr3_end` − 1); the KI TCR set has no gapped sequences, so
  `examples/germline_anchors.rs` numbers each V (with a J of its locus) and each J (after a
  V, best of three frames) with immunum, as fake receptors, and takes IMGT 104 / 118. It
  agrees with OGRDB on all 361 IG V alleles it can number. `fetch_refs.py` writes the
  column for new parts; `--anchors` added it to the parts on disk once (OGRDB releases
  fetched again, sequences checked unchanged, so only the sha256 changed; the page fetches
  parts with `cache: "no-cache"` for that). Empty anchors (10 novel TR alleles, uploaded
  sets) fall back to the motif in `refs.rs`: V the first Cys with Tyr/Phe two codons
  before it (Y-Y-C-C: the first, as in IMGT; Y-C-C: the second), J tiered [WF]G.G.
- **Input calls:** `input.rs` keeps an AIRR table's `v_call`/`d_call`/`j_call` as meta
  `input_*_call`; `annotate::input_calls` compares them with ours (same / allele / gene /
  none). Ours stay the calls; the list marks differences with ≠, and the AIRR export
  carries `input_v_call` … next to ours.
- **Loci:** each locus has its colour (`--loc-IGH` … in style.css, light and dark);
  `locPill()` in app.js draws it. Clicking a locus in the bar switches it off
  (`refs::set_locus_on`): its V genes are not searched, so reads of it get no call. The
  setting is global like the germline set, kept in projects (`loci_off`) and in
  localStorage.
- **Benchmark:** `bench/run.sh` simulates rearrangements (`bench/simulate.py`: the seven
  loci take turns, 14 000 by default, antibodies cycle through 0–15 % mutation), builds
  IgBLAST databases from the same germline set (`bench/igblast_db.py`), runs both tools
  (receptorview through `examples/annotate.rs`, one thread) and plots `docs/benchmark.png`
  by locus (`bench/compare.py`). Run it in a scratch pixi env with bioconda `igblast` and
  `matplotlib`. Result for 0.5.5 + anchor fixes (2026-12-16): about equal accuracy,
  receptorview ~7× faster (30 s against 204 s). The truth's anchors are the germline
  set's own (sixth column), so simulation and annotation share them. Still open: 3 of the
  14 000 (out of frame, 15 % mutation) get a junction that runs past the J Trp/Phe codon. `run.sh`'s timing includes cargo's build;
  time `examples/annotate.rs` again on its own if it rebuilt.
- **Out-of-frame junctions:** run from the V Cys104 codon to the end of the J Trp/Phe118
  codon in the read (AIRR), taken from the V and J alignments, not from the numbering.
  When a mutated read's local alignment stops short of an anchor codon (V 3' end, J 5'
  end), `anchor_in_query` places it from the nearest aligned base (≤ 12 nt, no indel
  assumed). The anchors themselves come with the germline set (see Anchors below).
- **Version:** `version()` in lib.rs returns Cargo.toml's version; the bar and About show
  it. Releases are tagged `vX.Y.Z`.
- **Screenshots:** `scripts/screenshots.py` (Playwright) against a local server.
- **Colour by (alignment):** a per-residue value painted on the amino acids, next to the
  default mutation colouring: likelihood, hydropathy or charge. `view.rs` gives every
  residue cell an index `r` into `AlignmentView.aa` and ships `hydropathy` / `charge`
  alongside; `app.js` (`paintPart`, `COLOUR_BY`, `bucketOf`) puts them in five buckets and
  keeps the choice in localStorage. Likelihood comes from the language models below and is
  cached per chain in `plmScores`.
- **Language models:** AbLang2 (antibodies) and TCRLang (TCRs), both from the AbLang2
  package (Olsen, Moal & Deane, BSD-3; weights on Zenodo). `scripts/export_plm.py` exports
  each as one ONNX file, tokens → log-probabilities, quantized to int8 (160 MB → 57 MB;
  per-residue scores correlate 0.99 with fp32). Both are paired models, so a receptor's two
  chains are scored together in one run (`score()` in `structure-worker.js`, which the
  language models share with the structure models: same download, Cache Storage and
  session path). Export them with `pixi run models`, which now does structure and language
  models; CI downloads about 650 MB for this.
- **Credits / first visit:** `scripts/export_credits.py` (pixi task `credits`, run by
  `serve` and in CI after `vendor`) writes `web/credits.json` (not committed) from `cargo metadata` and
  tools/package.json, so versions and licences are the ones actually shipped; model and
  germline terms are kept in that script. The page shows it as a dialog on a first visit
  (localStorage `receptorview-notice-seen`, compared with `NOTICE_VERSION` in app.js: bump
  it to show the notice again) and from About. It names the commercial-use risks (KI TCR,
  CC BY attribution) and says the models are ONNX, int8 for the language models, cached in
  the browser.
- **Downloads are one file:** `Session::export(kind, only)` writes all chains, or a
  receptor's chains, into one file (AIRR: a row per chain, paired chains share a
  cell_id). The detail offers downloads per receptor, not per chain.
- **Protein input:** `annotate_protein` aligns the protein (`align::AA`, identity
  scoring) to every V allele translated in its frame (`Refs::translated`, from the
  anchor codon), then J of that locus after the V; numbering is restricted to the V's
  chain. Hit coordinates are residues. `protein_mutations` gives aa changes, SHM counts
  (aa only) and the germline-reverted protein. No D or C calls; alleles differing only by
  silent changes come out as ties. A test checks the examples' proteins get the same
  calls as their nucleotide sequences.
- **Curation:** `src/curation.rs`. Per record (`Session::curation`, parallel to
  `records`): status, note, locus and productivity corrections, and fixed bases (the
  fixed sequence, oriented as annotated, plus the list of fixes for undo; the record keeps
  the original read). End choices (`annotate::Ends`: don't fill 5′/3′ from germline, cut
  more read bases) live in `Overrides` because they change the annotation. Ends and bases
  are edited in the alignment, not the curation card: a bar above it (`endsBar`) shows
  each end and the fixed bases; clicking a read base offers fix, delete and "trim 5′ to
  here" / "trim 3′ from here"; clicking a germline-filled base stops filling that end.
  Cut read bases are drawn struck through (`Completion.read_from/read_to/cut_5/cut_3`,
  cell field `e`), with the germline that replaces them under them. Every change
  goes to `Session::log` with the time the page passes as `when`. Any change by hand turns
  a new chain into "edited"; a receptor's status combines its chains' (flagged if any,
  reviewed/excluded only if all). Exports: `curated` (AIRR without excluded chains, with
  curation_status/note/edits and sequence_original) and `log` (TSV). Keys in the page:
  r reviewed (and next), f flag, x exclude (and next), u back to review.
- **Projects:** `src/project.rs` writes the input records, chosen alleles, manual pairs,
  numbering scheme and germline set (an uploaded set as its full text) as
  `receptorview-project` JSON, version 1; annotations are recomputed on open. New fields
  need serde defaults so old files keep loading; a newer version is refused with a
  message. The page autosaves it to IndexedDB (`receptorview` / `projects` / `current`)
  600 ms after a change, restores it on load, and saves/opens `.receptorview.json` files
  from the toolbar (or by dropping one). Undo/redo keeps up to 40 whole-project snapshots in
  memory (taken at each autosave), so Clear session needs no confirmation. The worker returns parsed JSON, so the page
  stringifies the project before storing it.
- **Pairing state:** `Session.manual` holds the user's pairs and splits by chain index and
  is cleared with a new input; receptors are recomputed on every call (cheap). The 3D
  partner `Auto` (-1) is the receptor partner, resolved in `session.rs`.
- **References:** `refs()` returns the loaded set (`RwLock<Option<&'static Refs>>`, leaked
  on swap) or the built-in one. `classify()` reads locus/segment from allele names.
  Reference tests run in their own test binary (`tests/reference.rs`) because the set is
  process-global.
- **3D:** ImmuneBuilder ONNX models (atom14 output) via onnxruntime-web, single-threaded
  (Pages has no COOP/COEP). Models download on first use and stay in Cache Storage
  (`receptorview-models-v1`) until the user deletes them from the card (a requirement). Trastuzumab Fv vs 1N8Z: 0.47 Å CA RMSD (probably in the training set).
  ImmuneBuilder's glycine atom list repeats "CA" as the CB placeholder; the PDB writer
  skips repeats.
  PDB chains are H/L for antibodies and the locus letter for TCRs (B/A, D/G). Without
  WebGL (e.g. a VM without GPU) the card says so and offers the PDB only. Headless check:
  Playwright Chromium with `--use-angle=swiftshader --enable-unsafe-swiftshader`.

## Plan for next session

Curation roadmap (agreed 2026-12-15), in this order; step 1 is done:
1. ~~Full-window shell and a sortable, filterable list.~~
2. ~~Pairs as the main unit.~~ Not done: dragging an unpaired chain onto a receptor (the
   partner picker covers it).
3. ~~Session persistence.~~
3b. ~~Versioned germline sets~~ (decided 2026-12-15): species dropdown plus a version
   dropdown, latest by default.
3c. ~~Calls already in an AIRR input~~ (decided 2026-12-15): we use our own calls (SHM,
   CDRs and numbering need our alignment) and mark each one where the input's differs.
4. ~~Curation.~~ Not done: free-text call corrections (names outside the germline set,
   e.g. a novel allele) and fixing residues of protein input (no alignment to click).
4b. ~~Per-residue language-model scores.~~ Done: AbLang2 / TCRLang as a "Colour by"
   option in the alignment. Not done: a list of the least likely residues, and scores in
   the exports. ANARCII was considered and dropped (it predicts numbering tokens, so it
   has no amino-acid distribution to read a likelihood from); AntiBERTa2 too (810 MB and
   its licence is not open).
5. ~~Germline V/J calls from protein.~~
6. **Junction analysis:** N1/D/N2, P nucleotides, 3′V/5′D/3′D/5′J trimming.
7. **AIRR alignment columns + CIGARs, and a Summary tab** (gene usage, CDR3 length, SHM).

Plasmid support (idea, raised 2026-12-15; a whole new feature, not started). Today a
plasmid works only when it carries one chain: `annotate_nt` takes the best V over the
whole sequence and looks for J after it, so the vector is ignored and the C gene gives
the isotype (tested with synthetic 5.8 kb vectors around germline inserts, both
strands, in about 1.5 s each). Gaps found:
- A plasmid with two chains (heavy-2A-light, bicistronic) reports only the best V; the
  light chain appears only as an "alternative" in the heavy chain's V list.
- Nothing is known about the vector: promoter, leader/signal peptide, tags, 2A/linker,
  selection marker, ORFs, restriction sites.
Sketch: find every V(D)J region in the sequence and make each one a record
(`plasmid_1`, `plasmid_2`, pairing automatically), then a plasmid map (circular or linear)
annotating the vector features and the chains, perhaps with a small built-in feature
library (common promoters, tags, 2A peptides) and ORF finding. Decide the scope first:
splitting chains is small and useful alone; the map is the big part.

Older items, still open:

1. **AIRR completeness:** fill `sequence_alignment`, `germline_alignment` and the
   `v/d/j/c_cigar` columns from `Annotation.alignment`.
2. **3D follow-ups:** touch/pointer events for the selection strip; fp16/int8 weights;
   the 4-model ensemble for per-residue error if size allows; γδ TCR caveat.
3. **References:** mouse TCR (no community set; Ensembl GRCm39 TR genes would need the
   leader trimmed); optionally remember an uploaded reference in IndexedDB.
4. **C genes:** report the C sequence and its translation in the sequences card; use C
   to validate the frame past J.
5. **Smaller items:** a lazily loaded Excel reader to shrink the WASM; the unpaired-cysteine flag also fires for germline cysteines.

## Known caveats / open questions

- **KI TCR licence:** the KI TCR site asks non-academic users to contact the authors. The first-visit notice names the
  restriction.
- **AIRR export:** `sequence_alignment`, `germline_alignment` and the CIGAR columns are
  empty.
- **D calls are weak:** at least 5 matching nt is enough.
- **CDR3/J-only reads:** a read needs a V hit. One under 60 nt counts only if it is solid
  itself (≥ 40 nt at ≥ 90%) or has a solid J after it (≥ 18 nt at ≥ 80%); otherwise chance
  hits got through (a 35 nt repeat as TRBV11-1, a TRB read as a mouse IGHV).
- **Unpaired-cysteine flag:** also fires for germline cysteines (e.g. TRBV20-1 Cys13).
- **Bundle size:** the WASM grew to 1.9 MB with calamine. It could be split so the Excel
  reader loads lazily.
- **Speed:** about 3 ms per sequence in the browser (900 simulated sequences: 2.8 s in WASM,
  1.8 s native; was 20 s). Nearly all of it is Smith-Waterman against the 40 V candidates.
  `align::local_many` aligns one query against eight alleles at once in i16 SIMD lanes
  (`src/lanes.rs`: SSE2, WASM simd128 via `.cargo/config.toml`, plain arrays elsewhere,
  e.g. arm64 Macs) with exactly `local`'s results (test `many_equals_local`).
  Gene calls (orientation, V/D/J/C hits; protein V/J) are kept per sequence in
  `annotate/calls.rs`, keyed by the germline set's address (sets are never freed), the loci
  switched off, the sequence and the hand-picked alleles. Everything after them (numbering,
  mutations, completion …) is recomputed. immunum's results are kept too
  (`numbering::number`, by protein, chains and scheme; each annotation numbers IMGT, the
  chosen scheme and Kabat for the Vernier residues). So a new scheme takes about 0.1 s for
  900 sequences in WASM (0.3 s in the page) and going back to a germline set used before
  as little; a new set still aligns (~2.6 s) (test
  `new_scheme_reuses_gene_calls_with_the_same_result`). Kept: 20 000 gene calls (~5 kB
  each) and 60 000 numberings (a few kB each, up to three per sequence), then each cache
  starts again. Kept low on purpose (decided 2026-12-16): the sweet spot is 1–100 sequences;
  a cellranger FASTA of tens of thousands must work and stay usable, but may be slow (past
  ~20 000 sequences a new scheme aligns again). The refresh chunks grow to about 50 ms each.
  immunum takes no species and reports none (only chain, scheme, positions, confidence),
  so there is nothing to check against the germline set's species.
  `run()` in app.js shows a new input as it is annotated: the first 4 sequences (≈100 ms to
  the list and first receptor), then chunks of 25 in the background, the list repainted at
  most every 250 ms; the worker answers clicks between chunks. Annotating the same input
  again (numbering, germline set, loci, undo) uses `refresh` (`Session::refresh`): rows are
  replaced in place, the receptor on screen first (also one picked meanwhile), then the list
  from the top. `load_project` keeps the old results when the sequences are the same, so
  undo/redo goes this way too. A card in the bottom right ("Aligning sequences", or "Numbering sequences" for a new scheme; bar,
  count, and what started it: "Kabat numbering", "new germline set", "IGK switched off",
  "undo"; `run(why)` and `progress` in app.js) shows when a run takes over 0.5 s; it replaced the germline
  swap's top bar and greyed-out workspace.
- **Large inputs (50 000 sequences):** the list is virtual (`renderTable` / `paintRows` in
  app.js: only the rows in view plus 25 on each side, spacer rows for the rest, one row
  height measured from the page; `revealSelected` scrolls only on key moves and jumps, and
  the scroll position survives redraws). `receptorOf` is a Map, sorting computes each
  value once and uses one `Intl.Collator`. The worker keeps the receptors per change
  (`session::read_paired`; `session::with` forgets them, `with_same_pairs` keeps them for a
  status or note and only updates statuses, and the page then asks `receptors_of` for the
  changed ones). The 3D partner picker offers the 200 closest names, like the pairing
  picker. Autosave makes the project text once (`callText`, no JSON round trip), and undo
  keeps at most ~300 M characters of snapshots (at least one step). A status key with 50k
  sequences: ~30 ms to the updated card (was ~1.4 s); renumbering 50k repeated sequences:
  ~6 s (the annotation steps after the gene calls, ~0.1 ms each).
- **Alpha:** the page says so (badge in the bar, note in About). Results, project files
  and exports can still change.
- **IMGT and numbering:** immunum's numbering consensus is built from IMGT/GENE-DB
  germlines, while the gene calls use no IMGT references.
