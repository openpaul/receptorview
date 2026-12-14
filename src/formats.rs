//! Binary input formats: spreadsheets (via calamine) and Sanger ABIF (.ab1) traces.

use calamine::{open_workbook_auto_from_rs, Reader};
use std::io::Cursor;

/// First worksheet as rows of strings.
pub fn read_spreadsheet(bytes: &[u8]) -> Result<Vec<Vec<String>>, String> {
    let mut wb = open_workbook_auto_from_rs(Cursor::new(bytes.to_vec())).map_err(|e| e.to_string())?;
    let range = wb
        .worksheet_range_at(0)
        .ok_or_else(|| "the workbook has no sheets".to_string())?
        .map_err(|e| e.to_string())?;
    Ok(range
        .rows()
        .map(|row| row.iter().map(|c| c.to_string()).collect())
        .collect())
}

fn be_u16(b: &[u8], at: usize) -> Option<u16> {
    Some(u16::from_be_bytes(b.get(at..at + 2)?.try_into().ok()?))
}

fn be_u32(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_be_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

struct Entry<'a> {
    name: &'a [u8],
    number: u32,
    data: &'a [u8],
}

fn abif_entries(b: &[u8]) -> Option<Vec<Entry<'_>>> {
    if b.get(0..4)? != b"ABIF" {
        return None;
    }
    // root directory entry starts at byte 6
    let n = be_u32(b, 6 + 12)? as usize;
    let dir_offset = be_u32(b, 6 + 20)? as usize;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let e = dir_offset + i * 28;
        let name = b.get(e..e + 4)?;
        let number = be_u32(b, e + 4)?;
        let _elem_type = be_u16(b, e + 8)?;
        let size = be_u32(b, e + 16)? as usize;
        let data = if size <= 4 {
            b.get(e + 20..e + 20 + size)?
        } else {
            let off = be_u32(b, e + 20)? as usize;
            b.get(off..off + size)?
        };
        out.push(Entry { name, number, data });
    }
    Some(out)
}

/// Sample name and base calls of an ABIF trace (edited calls PBAS2, else PBAS1).
/// Uses the instrument's own base calls; no re-calling or quality trimming.
pub fn read_ab1(bytes: &[u8]) -> Result<(String, String), String> {
    let entries = abif_entries(bytes).ok_or("not an ABIF (.ab1) file")?;
    let find = |name: &[u8], num: u32| entries.iter().find(|e| e.name == name && e.number == num);
    let calls = find(b"PBAS", 2)
        .or_else(|| find(b"PBAS", 1))
        .ok_or("no base calls (PBAS) in trace")?;
    let seq: String = calls
        .data
        .iter()
        .map(|&b| (b as char).to_ascii_uppercase())
        .filter(|c| c.is_ascii_alphabetic())
        .collect();
    let name = find(b"SMPL", 1)
        .and_then(|e| {
            let len = *e.data.first()? as usize;
            e.data.get(1..1 + len).map(|s| String::from_utf8_lossy(s).trim().to_string())
        })
        .filter(|s| !s.is_empty())
        .unwrap_or_default();
    Ok((name, seq))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a minimal ABIF file with a PBAS2 and SMPL1 entry.
    fn fake_ab1(seq: &[u8], name: &str) -> Vec<u8> {
        let mut smpl = vec![name.len() as u8];
        smpl.extend_from_slice(name.as_bytes());
        let header_len = 128;
        let data_off = header_len;
        let dir_off = data_off + seq.len() + smpl.len();
        let mut b = vec![0u8; header_len];
        b[0..4].copy_from_slice(b"ABIF");
        b[4..6].copy_from_slice(&101u16.to_be_bytes());
        // root entry at 6: tdir, 1, type 1023, size 28, n entries, datasize, offset
        b[6..10].copy_from_slice(b"tdir");
        b[10..14].copy_from_slice(&1u32.to_be_bytes());
        b[14..16].copy_from_slice(&1023u16.to_be_bytes());
        b[16..18].copy_from_slice(&28u16.to_be_bytes());
        b[18..22].copy_from_slice(&2u32.to_be_bytes());
        b[22..26].copy_from_slice(&56u32.to_be_bytes());
        b[26..30].copy_from_slice(&(dir_off as u32).to_be_bytes());
        b.extend_from_slice(seq);
        b.extend_from_slice(&smpl);
        let entry = |name: &[u8], num: u32, size: usize, off: usize| {
            let mut e = Vec::new();
            e.extend_from_slice(name);
            e.extend_from_slice(&num.to_be_bytes());
            e.extend_from_slice(&2u16.to_be_bytes());
            e.extend_from_slice(&1u16.to_be_bytes());
            e.extend_from_slice(&(size as u32).to_be_bytes());
            e.extend_from_slice(&(size as u32).to_be_bytes());
            e.extend_from_slice(&(off as u32).to_be_bytes());
            e.extend_from_slice(&0u32.to_be_bytes());
            e
        };
        b.extend(entry(b"PBAS", 2, seq.len(), data_off));
        b.extend(entry(b"SMPL", 1, smpl.len(), data_off + seq.len()));
        b
    }

    #[test]
    fn parses_ab1() {
        let f = fake_ab1(b"acgtNNACGT", "clone7");
        assert_eq!(read_ab1(&f).unwrap(), ("clone7".to_string(), "ACGTNNACGT".to_string()));
        assert!(read_ab1(b"not a trace").is_err());
    }
}
