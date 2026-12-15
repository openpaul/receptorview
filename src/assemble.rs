//! Merge the parts of a germline version into one table. Shared by the library and build.rs.

/// A version's rows from its parts' texts, in the manifest's order: sorted by locus, segment
/// and allele, keeping the first of a name.
pub fn assemble(texts: &[&str]) -> String {
    let mut rows: Vec<Vec<&str>> = texts.iter().flat_map(|t| t.lines()).filter(|l| !l.is_empty()).map(|l| l.split('\t').collect()).filter(|f: &Vec<&str>| f.len() >= 5).collect();
    let seg = |x: &str| "VDJC".find(x).unwrap_or(4);
    rows.sort_by(|a, b| (a[0], seg(a[1]), a[2]).cmp(&(b[0], seg(b[1]), b[2])));
    let mut seen = std::collections::HashSet::new();
    rows.into_iter().filter(|r| seen.insert((r[0], r[2]))).map(|r| r.join("\t") + "\n").collect()
}
