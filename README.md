# receptorview

BCR and TCR V(D)J annotation for human, and mouse antibodies, that runs entirely in the browser (Rust → WebAssembly).
Paste sequences or drop files (FASTA, CSV/TSV, Excel, AIRR TSV/Parquet, Sanger .ab1);
sequences never leave the page.

**Access it here:** [https://openpaul.github.io/receptorview/](https://openpaul.github.io/receptorview/)

![Paired antibodies and TCRs in the list, one receptor's chains side by side](docs/screenshots/overview.png)

| Alignment to germline | Curation | Mutations |
|---|---|---|
| ![Codon-aligned read and germline with IMGT numbering, regions and mutations](docs/screenshots/alignment.png) | ![Status, note, locus, productivity and end choices per chain](docs/screenshots/curation.png) | ![Somatic mutations by region](docs/screenshots/mutations.png) |

It does a lot of things, but the main features are:

- Use OGRDB germline sets to annotate BCR and TCR on your computer fast ([OGRDB](https://ogrdb.airr-community.org))
- Use Immunum numbering (IMGT, Kabat, Chothia, Martin, AHo) and regions (CDR, FR, vernier) ([immunum](https://github.com/immunum/immunum))
- Allows you to view and curate your sequences, including changing the germline gene assignment and filling in missing nucleotides at the start or end of the sequence

Much more such as 3D modelling, liability motifs, physicochemical properties, and export to AIRR TSV or completed FASTA.

## Benchmark against IgBLAST

14 000 simulated human rearrangements, 2000 for each locus (IGH, IGK, IGL, TRA, TRB, TRG,
TRD), from the built-in germline set: random V/D/J alleles, trimmed ends, N additions,
somatic mutations of 0–15 % in antibody V and J (each rate equally often), and about 10 %
out of frame. IgBLAST 1.22 (bioconda) got databases built from the same germline set, so
both tools choose among the same alleles, and was told which sequences are antibodies and
which TCRs; receptorview was not.

![Accuracy of receptorview and IgBLAST on simulated rearrangements by locus, and antibodies by mutation rate](docs/benchmark.png)

| Correct (14 000 sequences) | receptorview | IgBLAST |
|---|---:|---:|
| V gene | 99.8% | 99.8% |
| J gene | 99.9% | 99.7% |
| D gene (IGH, TRB, TRD) | 90.6% | 89.0% |
| Junction, exact to the base | 100.0% | 99.8% |
| Productive | 100.0% | 99.9% |

Gene calls count as right when the first allele named belongs to a true gene (alleles
identical over the simulated part are ties). The tools are about equally accurate; the
differences are in heavily mutated antibodies, where receptorview keeps the junction exact.
receptorview is about 7× faster (30 s against 204 s for the 14 000 sequences, one thread
each). Simulated data are kinder than real reads: no sequencing errors, no indels, no novel
alleles. Rerun with `bench/run.sh <work dir> [n] [seed]` (needs igblast and matplotlib).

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


## LLM notice

This code was almost entirely LLM generated by Claude Code Opus 5.5, Opus 5 and Sonnet 5.5.