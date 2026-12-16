//! Turn pasted text and opened files into records: FASTA, FASTQ, CSV/TSV (pasted from Excel
//! or an AIRR file), spreadsheets and Sanger traces. Tables are read by column name, or by
//! content. FASTQ and traces keep their per-base quality.

use crate::formats;
use std::collections::BTreeMap;

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Record {
    pub id: String,
    pub sequence: String,
    /// cell_id, clone_id, input_locus, sample
    pub meta: BTreeMap<String, String>,
    /// Phred score per base of `sequence` (FASTQ, Sanger trace)
    pub quality: Option<Vec<u8>>,
}

/// Records plus a one-line description of what was read ("TSV: 12 rows, sequence column …").
#[derive(Debug, Default)]
pub struct Parsed {
    pub records: Vec<Record>,
    pub info: String,
}

const ID_COLS: [&str; 7] = ["sequence_id", "seq_id", "id", "name", "contig_id", "sample", "clone"];
const SEQ_COLS: [&str; 11] = [
    "sequence", "seq", "nt", "nucleotide", "sequence_nt", "contig", "full_sequence", "sequence_aa", "aa", "protein",
    "sequence_alignment",
];
const CELL_COLS: [&str; 3] = ["cell_id", "barcode", "cell"];
const CLONE_COLS: [&str; 4] = ["clone_id", "clonotype_id", "raw_clonotype_id", "clonotype"];
const LOCUS_COLS: [&str; 2] = ["locus", "chain"];
/// the input's own gene calls, kept to compare with ours
const CALL_COLS: [(&str, &str); 3] = [("input_v_call", "v_call"), ("input_d_call", "d_call"), ("input_j_call", "j_call")];

/// Text from the text box: a table if the first line is a header row, FASTQ if it starts
/// with `@`, else FASTA.
pub fn parse_text(text: &str) -> Parsed {
    match sniff_table(text) {
        Some(d) => rows_to_records(&parse_delimited(text, d), if d == '\t' { "TSV" } else { "CSV" }),
        None if is_fastq(text) => match fastq(text) {
            Ok(records) => Parsed { info: format!("FASTQ: {}", count(records.len(), "read")), records },
            Err(e) => Parsed { records: vec![], info: format!("FASTQ: {e}") },
        },
        None => Parsed { records: fasta(text), info: String::new() },
    }
}

fn count(n: usize, what: &str) -> String {
    format!("{n} {what}{}", if n == 1 { "" } else { "s" })
}

/// FASTQ: the first line that isn't empty starts with `@`.
fn is_fastq(text: &str) -> bool {
    text.lines().find(|l| !l.trim().is_empty()).is_some_and(|l| l.trim_start().starts_with('@'))
}

/// FASTQ records (Phred+33), also wrapped over several lines; FASTA records (`>`) may be mixed
/// in (the text box shows reads without quality so). Quality lines are read by length, so
/// they may start with `@` or `>`.
fn fastq(text: &str) -> Result<Vec<Record>, String> {
    let mut lines = text.lines().map(str::trim).enumerate().peekable();
    let mut out = Vec::new();
    while let Some((n, line)) = lines.next() {
        if line.is_empty() {
            continue;
        }
        let (fasta, id) = match (line.strip_prefix('@'), line.strip_prefix('>')) {
            (Some(id), _) => (false, id),
            (_, Some(id)) => (true, id),
            _ => return Err(format!("line {}: expected a read header starting with @", n + 1)),
        };
        let id = if id.trim().is_empty() { format!("read_{}", out.len() + 1) } else { id.trim().to_string() };
        let mut sequence = String::new();
        while let Some((_, l)) = lines.next_if(|(_, l)| !l.starts_with('+') && !l.starts_with('@') && !l.starts_with('>')) {
            sequence.push_str(l);
        }
        if fasta {
            out.push(Record { id, sequence, ..Default::default() });
            continue;
        }
        if lines.next_if(|(_, l)| l.starts_with('+')).is_none() {
            return Err(format!("read “{id}”: no “+” line after the sequence"));
        }
        let mut qual = String::new();
        while qual.len() < sequence.len() {
            match lines.next() {
                Some((_, l)) => qual.push_str(l),
                None => break,
            }
        }
        if qual.len() != sequence.len() {
            return Err(format!("read “{id}”: {} bases but {} quality scores", sequence.len(), qual.len()));
        }
        let quality = crate::quality::from_phred33(&qual).map_err(|e| format!("read “{id}”: {e}"))?;
        if !sequence.is_empty() {
            out.push(Record { id, sequence, meta: BTreeMap::new(), quality: Some(quality) });
        }
    }
    Ok(out)
}

/// An opened or dropped file, by extension and then by content.
pub fn read_file(name: &str, bytes: &[u8]) -> Result<Parsed, String> {
    let ext = name.rsplit('.').next().unwrap_or("").to_ascii_lowercase();
    match ext.as_str() {
        "xlsx" | "xls" | "xlsm" | "ods" => Ok(rows_to_records(&formats::read_spreadsheet(bytes)?, name)),
        "ab1" | "abi" | "ab!" => {
            let (sample, sequence, quality) = formats::read_ab1(bytes)?;
            let id = name.rsplit_once('.').map_or(name, |x| x.0).to_string();
            let info = format!(
                "{name}: Sanger trace, {} base calls{}",
                sequence.len(),
                quality.as_deref().map_or(" (no quality scores)".into(), |q| format!(", {}", crate::quality::summary(q)))
            );
            let meta = BTreeMap::from([("sample".to_string(), sample)]);
            Ok(Parsed { records: vec![Record { id, sequence, meta, quality }], info })
        }
        "fastq" | "fq" => {
            let records = fastq(&String::from_utf8_lossy(bytes))?;
            Ok(Parsed { info: format!("{name}: {}", count(records.len(), "read")), records })
        }
        _ => {
            let text = String::from_utf8_lossy(bytes);
            let delim = match ext.as_str() {
                "csv" => Some(','),
                "tsv" | "tab" => Some('\t'),
                _ => sniff_table(&text),
            };
            Ok(match delim {
                Some(d) => rows_to_records(&parse_delimited(&text, d), name),
                None if is_fastq(&text) => {
                    let records = fastq(&text)?;
                    Parsed { info: format!("{name}: {}", count(records.len(), "read")), records }
                }
                None => {
                    let records = fasta(&text);
                    let info = format!("{name}: {} sequence{}", records.len(), if records.len() == 1 { "" } else { "s" });
                    Parsed { records, info }
                }
            })
        }
    }
}

/// FASTA or bare sequence(s). Unnamed records are called `query` (or `query_1`, `query_2` …).
fn fasta(text: &str) -> Vec<Record> {
    crate::seq::parse_fasta(text)
        .into_iter()
        .map(|(id, sequence)| Record { id, sequence, ..Default::default() })
        .collect()
}

/// Records as FASTA, or FASTQ for those with quality (to show opened files in the text box;
/// `parse_text` reads it back with the scores).
pub fn to_fasta(records: &[Record]) -> String {
    records
        .iter()
        .map(|r| match &r.quality {
            Some(q) => format!("@{}\n{}\n+\n{}\n", r.id, r.sequence, crate::quality::to_phred33(q)),
            None => format!(">{}\n{}\n", r.id, r.sequence),
        })
        .collect()
}

/// Minimal RFC 4180 CSV/TSV reader: quoted fields, doubled quotes, CRLF; blank rows dropped.
pub fn parse_delimited(text: &str, delim: char) -> Vec<Vec<String>> {
    let mut rows = Vec::new();
    let mut row: Vec<String> = Vec::new();
    let mut field = String::new();
    let mut quoted = false;
    let mut chars = text.chars().peekable();
    let end_row = |row: &mut Vec<String>, field: &mut String, rows: &mut Vec<Vec<String>>| {
        row.push(std::mem::take(field));
        if row.iter().any(|x| !x.is_empty()) {
            rows.push(std::mem::take(row));
        } else {
            row.clear();
        }
    };
    while let Some(c) = chars.next() {
        if quoted {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    field.push('"');
                    chars.next();
                } else {
                    quoted = false;
                }
            } else {
                field.push(c);
            }
        } else if c == '"' && field.is_empty() {
            quoted = true;
        } else if c == delim {
            row.push(std::mem::take(&mut field));
        } else if c == '\n' || c == '\r' {
            if c == '\r' && chars.peek() == Some(&'\n') {
                chars.next();
            }
            end_row(&mut row, &mut field, &mut rows);
        } else {
            field.push(c);
        }
    }
    end_row(&mut row, &mut field, &mut rows);
    rows
}

/// The delimiter, if the text's first line is a header row naming a sequence or ID column.
pub fn sniff_table(text: &str) -> Option<char> {
    let first = text.trim_start().lines().next().unwrap_or("");
    if first.starts_with('>') || first.starts_with('@') {
        return None;
    }
    ['\t', ',', ';'].into_iter().find(|&d| {
        let cols: Vec<String> = first.split(d).map(|c| c.trim().trim_matches('"').to_lowercase()).collect();
        cols.len() > 1 && cols.iter().any(|c| SEQ_COLS.contains(&c.as_str()) || ID_COLS.contains(&c.as_str()))
    })
}

fn looks_like_sequence(v: &str) -> bool {
    let v = v.trim();
    v.len() >= 20 && v.chars().all(|c| c.is_ascii_alphabetic() || matches!(c, '*' | '.' | '-') || c.is_whitespace())
}

/// A header word `name` or `id` on its own ("Antibody name", "id"), not inside `sequence_id`.
fn mentions_name_or_id(h: &str) -> bool {
    h.split(|c: char| !(c.is_alphanumeric() || c == '_')).any(|w| w == "name" || w == "id")
}

/// Rows (the first is the header) → records. Picks the id, sequence, cell, clone and locus
/// columns by name; without a named sequence column, the column that looks most like sequences.
pub fn rows_to_records(rows: &[Vec<String>], source: &str) -> Parsed {
    let Some((head, body)) = rows.split_first() else {
        return Parsed { records: vec![], info: "empty table".into() };
    };
    let header: Vec<&str> = head.iter().map(|h| h.trim()).collect();
    let lower: Vec<String> = header.iter().map(|h| h.to_lowercase()).collect();
    let find = |names: &[&str]| names.iter().find_map(|n| lower.iter().position(|h| h == n));
    fn cell(r: &[String], c: usize) -> &str {
        r.get(c).map_or("", |x| x.as_str())
    }

    let seq_col = find(&SEQ_COLS).or_else(|| {
        (0..header.len())
            .map(|c| (c, body.iter().take(50).filter(|r| looks_like_sequence(cell(r, c))).count()))
            .filter(|x| x.1 > 0)
            .max_by(|a, b| a.1.cmp(&b.1).then(b.0.cmp(&a.0)))
            .map(|x| x.0)
    });
    let Some(seq_col) = seq_col else {
        return Parsed { records: vec![], info: format!("{source}: no sequence column found") };
    };
    // id: a known name, else a header mentioning name/id, else the first other column with unique values
    let id_col = find(&ID_COLS)
        .or_else(|| lower.iter().enumerate().position(|(c, h)| c != seq_col && mentions_name_or_id(h)))
        .or_else(|| {
            (0..header.len()).find(|&c| {
                let vals: Vec<&str> = body.iter().map(|r| cell(r, c).trim()).collect();
                c != seq_col && vals.iter().all(|v| !v.is_empty()) && vals.iter().collect::<std::collections::HashSet<_>>().len() == vals.len()
            })
        });
    let mut meta_cols = vec![("cell_id", find(&CELL_COLS)), ("clone_id", find(&CLONE_COLS)), ("input_locus", find(&LOCUS_COLS))];
    meta_cols.extend(CALL_COLS.iter().map(|(k, col)| (*k, find(&[*col]))));

    let records: Vec<Record> = body
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            let sequence: String = cell(r, seq_col).chars().filter(|c| !c.is_whitespace() && *c != '.' && *c != '-').collect();
            if sequence.is_empty() {
                return None;
            }
            let id = id_col.map(|c| cell(r, c)).filter(|x| !x.is_empty()).map_or(format!("row_{}", i + 2), str::to_string);
            let meta = meta_cols
                .iter()
                .filter_map(|(k, c)| c.map(|c| cell(r, c)).filter(|v| !v.is_empty()).map(|v| (k.to_string(), v.to_string())))
                .collect();
            Some(Record { id, sequence, meta, quality: None })
        })
        .collect();
    let mut cols = vec![format!("sequence column “{}”", header[seq_col])];
    if let Some(c) = meta_cols[0].1 {
        cols.push(format!("cells “{}”", header[c]));
    }
    if let Some(c) = meta_cols[1].1 {
        cols.push(format!("clones “{}”", header[c]));
    }
    if meta_cols[3..].iter().any(|c| c.1.is_some()) {
        cols.push("its V/D/J calls kept for comparison".into());
    }
    let info = format!("{source}: {} rows, {}", records.len(), cols.join(", "));
    Parsed { records, info }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SEQ: &str = "GAGGTGCAGCTGGTGGAGTCTGGG";

    #[test]
    fn fasta_and_bare_sequences() {
        let p = parse_text(&format!(">a one\n{SEQ}\n{SEQ}\n>b\n{SEQ}\n"));
        assert_eq!(p.records.len(), 2);
        assert_eq!(p.records[0].id, "a one");
        assert_eq!(p.records[0].sequence.len(), 2 * SEQ.len());
        assert_eq!(parse_text(SEQ).records[0].id, "query");
    }

    #[test]
    fn quoted_csv_and_crlf() {
        let rows = parse_delimited("a,b\r\n\"x, \"\"y\"\"\",2\r\n\r\n", ',');
        assert_eq!(rows, vec![vec!["a", "b"], vec!["x, \"y\"", "2"]]);
    }

    #[test]
    fn airr_table_with_cells() {
        let text = format!("sequence_id\tsequence\tcell_id\tclone_id\tlocus\nh1\t{SEQ}\tAAAC\t1\tIGH\nl1\t{SEQ}\tAAAC\t\tIGK\n");
        let p = parse_text(&text);
        assert_eq!(p.records.len(), 2);
        assert_eq!(p.records[0].meta["cell_id"], "AAAC");
        assert_eq!(p.records[0].meta["input_locus"], "IGH");
        assert!(!p.records[1].meta.contains_key("clone_id"));
        assert!(p.info.starts_with("TSV: 2 rows, sequence column “sequence”, cells “cell_id”, clones “clone_id”"), "{}", p.info);
    }

    #[test]
    fn unnamed_columns_found_by_content() {
        let rows = vec![
            vec!["Antibody name".to_string(), "Heavy".to_string()],
            vec!["mAb1".to_string(), format!("{SEQ}.{SEQ}")],
        ];
        let p = rows_to_records(&rows, "sheet");
        assert_eq!(p.records[0].id, "mAb1");
        assert_eq!(p.records[0].sequence, format!("{SEQ}{SEQ}"));
    }

    #[test]
    fn fastq_reads() {
        let text = format!("@r1 desc\n{SEQ}\n+r1 desc\n{}\n\n@r2\nACG\nT\n+\n@@\n>!\n", "I".repeat(SEQ.len()));
        let p = parse_text(&text);
        assert_eq!(p.info, "FASTQ: 2 reads");
        assert_eq!(p.records[0].id, "r1 desc");
        assert_eq!(p.records[0].quality.as_deref().unwrap(), vec![40; SEQ.len()].as_slice());
        // wrapped, and a quality line starting with @ or >
        assert_eq!(p.records[1].sequence, "ACGT");
        assert_eq!(p.records[1].quality.as_deref().unwrap(), &[31, 31, 29, 0]);
        // what the text box shows reads back the same, with FASTA records mixed in
        let mut recs = p.records.clone();
        recs.push(Record { id: "plain".into(), sequence: SEQ.into(), ..Default::default() });
        assert_eq!(parse_text(&to_fasta(&recs)).records, recs);
        assert!(parse_text("@r\nACGT\n+\nII\n").info.contains("4 bases but 2 quality scores"));
        assert!(read_file("x.fq", b"@r\nACGT\nIIII\n").is_err());
        assert_eq!(read_file("x.txt", format!("@a\n{SEQ}\n+\n{}\n", "5".repeat(SEQ.len())).as_bytes()).unwrap().records[0].quality.as_ref().unwrap()[0], 20);
    }

    #[test]
    fn sniffing() {
        assert_eq!(sniff_table("id;sequence\nx;ACGT"), Some(';'));
        assert_eq!(sniff_table(">id,sequence\nACGT"), None);
        assert_eq!(sniff_table(SEQ), None);
    }
}
