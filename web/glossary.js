// Short explanations for the abbreviations the page uses, shown as hover text.
// Static text only: no computation (that lives in Rust).

export const GLOSS = {
  // sequence units
  nt: "Nucleotides (DNA/RNA bases)",
  aa: "Amino acids (protein residues)",
  ID: "Sequence name from the input",
  Cell: "cell_id: the cell (barcode) this chain was sequenced from",
  Clone: "clone_id: the clonal family this chain belongs to",

  // gene segments
  V: "Variable gene: encodes most of the variable domain, including CDR1 and CDR2",
  D: "Diversity gene: contributes to CDR3 in heavy (IGH) and TRB/TRD chains",
  J: "Joining gene: encodes the end of the variable domain, including the end of CDR3",
  C: "Constant gene: encodes the constant region (sets the isotype)",
  "V gene": "Variable gene: encodes most of the variable domain, including CDR1 and CDR2",
  "D gene": "Diversity gene: contributes to CDR3 in heavy (IGH) and TRB/TRD chains",
  "J gene": "Joining gene: encodes the end of the variable domain, including the end of CDR3",
  "C gene": "Constant gene: encodes the constant region (sets the isotype)",
  "ORF/P": "Open reading frame or pseudogene: not a normally functional gene",
  Locus: "Which receptor chain: IGH/IGK/IGL for antibodies, TRA/TRB/TRG/TRD for T-cell receptors",
  Isotype: "Antibody class (IgM, IgG1, …) or light-chain type (κ, λ), from the constant gene",
  IGH: "Immunoglobulin heavy chain",
  IGK: "Immunoglobulin kappa light chain",
  IGL: "Immunoglobulin lambda light chain",
  TRA: "T-cell receptor alpha chain",
  TRB: "T-cell receptor beta chain",
  TRG: "T-cell receptor gamma chain",
  TRD: "T-cell receptor delta chain",

  // regions
  FR1: "Framework region 1: stable scaffold before CDR1",
  FR2: "Framework region 2: scaffold between CDR1 and CDR2",
  FR3: "Framework region 3: scaffold between CDR2 and CDR3",
  FR4: "Framework region 4: scaffold after CDR3 (encoded by J)",
  CDR1: "Complementarity-determining region 1: variable loop, contacts the antigen",
  CDR2: "Complementarity-determining region 2: variable loop, contacts the antigen",
  CDR3: "Complementarity-determining region 3: the most variable loop, formed at the V(D)J junction",
  "CDR3 (aa)": "Complementarity-determining region 3 (IMGT, without the conserved Cys104 and Trp/Phe118), as amino acids",
  Junction: "CDR3 plus the conserved Cys104 and Trp/Phe118 at its ends",
  Vernier: "Vernier residues: framework residues that sit under the CDRs and tune their shape (Foote & Winter)",
  Cys104: "Conserved cysteine at IMGT position 104; forms the domain's disulfide bond",
  "Trp/Phe118": "Conserved Trp (antibody heavy) or Phe at IMGT position 118, at the start of FR4",
  "Cys104 missing": "The conserved Cys104 (start of the junction) is not present",
  "Trp/Phe118 missing": "The conserved Trp/Phe118 (end of the junction) is not present",
  "stop codon": "The V(D)J contains a stop codon, so no full-length protein is made",
  "V–J out of frame": "V and J are not in the same reading frame",
  productive: "In frame, no stop codon, conserved Cys104 and Trp/Phe118 present",
  "non-productive": "Out of frame, has a stop codon, or lacks Cys104 or Trp/Phe118",
  Productive: "Whether the rearrangement can encode a full protein: in frame, no stop codon, conserved Cys104 and Trp/Phe118 present",

  // numbering schemes
  imgt: "IMGT numbering: the standard for V(D)J genes, same positions for antibodies and TCRs",
  kabat: "Kabat numbering: classic antibody numbering",
  chothia: "Chothia numbering: Kabat variant with structurally placed CDR1/CDR2 loops",
  martin: "Martin (enhanced Chothia) numbering: Chothia refined with structural alignments",
  aho: "AHo numbering: Honegger & Plückthun, a structure-based scheme with a fixed length",
  IMGT: "IMGT numbering: the standard for V(D)J genes, same positions for antibodies and TCRs",
  Kabat: "Kabat numbering: classic antibody numbering",
  Chothia: "Chothia numbering: Kabat variant with structurally placed CDR1/CDR2 loops",
  Martin: "Martin (enhanced Chothia) numbering: Chothia refined with structural alignments",
  AHo: "AHo numbering: Honegger & Plückthun, a structure-based scheme with a fixed length",

  // mutations
  SHM: "Somatic hypermutation: mutations a B cell acquired after the V(D)J rearrangement",
  "V SHM": "Somatic hypermutation: share of V gene nucleotides that differ from germline",
  R: "Replacement mutation: changes the amino acid",
  S: "Silent mutation: does not change the amino acid",
  replacement: "Replacement mutation: changes the amino acid",
  silent: "Silent mutation: does not change the amino acid",
  indel: "Insertion or deletion relative to germline",
  insertion: "Nucleotides inserted relative to germline",
  deletion: "Nucleotides deleted relative to germline",
  Completed: "Germline nucleotides added where the read is truncated, to complete the V(D)J",
  Q: "Quality of the read base (Phred score) from your FASTQ or trace: Q20 means 1 error in 100, Q30 1 in 1000. Below Q20 is low quality.",
  "Germline pos": "Position within the germline gene sequence (1-based)",
  Change: "Germline base > base in your sequence",
  Type: "replacement, silent, insertion or deletion",
  Gene: "Which gene segment the position belongs to",

  // alignment row labels
  "Query aa": "Amino acids of your sequence (translated in the V frame)",
  "Query nt": "Nucleotides of your sequence",
  "Germline nt": "Nucleotides of the assigned germline gene. A dot means identical.",
  "Germline aa": "Amino acids of the assigned germline gene",
  Region: "Framework (FR) or CDR region this position falls in",
  Sequence: "Amino acids of the sequence",

  // properties
  pI: "Isoelectric point: the pH at which the domain has no net charge",
  GRAVY: "Grand average of hydropathy: mean Kyte–Doolittle hydropathy per residue. Above 0 is hydrophobic, below 0 hydrophilic.",
  MW: "Molecular weight of the variable domain",
  "ε280": "Molar extinction coefficient at 280 nm, in M⁻¹ cm⁻¹, from Trp, Tyr and cystines (all Cys assumed paired). Divide A280 by it for the molar concentration.",
  A280: "Absorbance at 280 nm, as measured on a spectrophotometer",
  Liability: "A sequence motif that can cause stability or manufacturing problems",
  Motif: "The residues that match the liability pattern",
  Position: "Position in the chosen numbering scheme",
  Severity: "How likely the motif is to be a real problem (high, medium, low)",
  "N-glycosylation": "N-X-S/T (X is not Pro): a sugar can be attached to the Asn, which changes the molecule",
  Deamidation: "Asn followed by Gly (or Ser/Thr/Asn in a CDR) can lose an amide group and change charge",
  Isomerization: "Asp followed by Gly (or Ser/Thr/Asp in a CDR) can rearrange to iso-Asp and change shape",
  Fragmentation: "Asp-Pro bonds can break under acid or heat (DP cleavage)",
  "Unpaired cysteine": "A cysteine without a disulfide partner can form unwanted bonds",
  "Oxidation (Met)": "Methionine in a CDR can be oxidised, which can reduce binding",
  "Oxidation (Trp)": "Tryptophan in a CDR can be oxidised, which can reduce binding",
  "Stop codon": "A stop codon (*) in the translated sequence",
  high: "High risk",
  medium: "Medium risk",
  low: "Low risk",

  // exports and formats
  AIRR: "Adaptive Immune Receptor Repertoire: the community standard format for receptor data",
  "AIRR TSV": "Download as an AIRR rearrangement table (tab-separated), for other immune-repertoire tools",
  TSV: "Tab-separated values",
  FASTA: "Plain-text sequence format: a >name line followed by the sequence",
  "Completed FASTA": "Download the sequences from FR1 codon 1 to the end of J, with missing ends filled from germline",
  JSON: "Download all results as JSON",
  OGRDB: "Open Germline Receptor Database, run by the AIRR Community",
  TIgGER: "Software that infers a personal germline genotype from repertoire data",
  IgDiscover: "Software that discovers novel germline alleles from repertoire data",
  PDB: "Protein Data Bank file: atom coordinates of the 3D model",
  PNG: "Picture of the current 3D view",
  Pairs: "Group chains from the same cell_id (or clone_id), heavy next to light",
  Table: "One row per sequence",
};

const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);

/** The explanation for a term, or "". Tries the exact key, then lower case. */
export const gloss = (key) => GLOSS[key] ?? GLOSS[String(key).toLowerCase()] ?? "";

/** `<abbr>` with hover text when the term is known, else plain text. `label` defaults to the term. */
export const ab = (key, label = key) => {
  const g = gloss(key);
  return g ? `<abbr title="${esc(g)}">${label}</abbr>` : label;
};

/** ` title="…"` attribute for a term, or "". */
export const titleAttr = (key) => {
  const g = gloss(key);
  return g ? ` title="${esc(g)}"` : "";
};
