//! Barcode file parsing.
//!
//! Tab-separated, one sample per line, '#' lines (e.g. a header) and blank lines ignored.
//!
//!   2 columns:  barcode <TAB> name              (single-barcode mode)
//!   3 columns:  i5 barcode <TAB> i7 barcode <TAB> name   (dual-index mode)
//!
//! `name` is the output file name / prefix. A trailing .fastq, .fq, .fastq.gz or .fq.gz
//! is stripped, because lpdemux adds its own extension.
//!
//! Internally every distinct barcode *sequence* is stored once, together with the samples
//! that use it. A sequence shared by several samples (for example one i5 used by many
//! samples) is legal; reads that can only be explained by such a sequence are ambiguous.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

/// Longest barcode the 64-bit Myers matcher can handle
pub const MAX_BARCODE_LEN: usize = 64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    Single,
    I5,
    I7,
}

impl Role {
    fn tag(self) -> &'static str {
        match self {
            Role::Single => "",
            Role::I5 => "i5",
            Role::I7 => "i7",
        }
    }
}

#[derive(Debug)]
pub struct Sample {
    /// Name as written in the barcode file
    pub name: String,
    /// Output prefix: the name without a FASTQ extension, with unsafe characters replaced
    pub stem: String,
}

#[derive(Debug)]
pub struct BarcodeSeq {
    pub seq: Vec<u8>,
    /// Samples that use this sequence (sorted, unique)
    pub samples: Vec<usize>,
    /// Label used in counts and `--everything` file names: `sample` (single-barcode mode)
    /// or `sample.i5` / `sample.i7` (dual-index mode); several users are joined with '+'
    pub label: String,
}

#[derive(Debug)]
pub struct BarcodeSet {
    pub dual_index: bool,
    pub samples: Vec<Sample>,
    pub seqs: Vec<BarcodeSeq>,
}

/// Which sample(s) a barcode, or a pair of barcodes, point to
#[derive(Debug, PartialEq, Eq)]
pub enum Owner {
    Nobody,
    One(usize),
    Several,
}

impl BarcodeSet {
    /// Sample shared by both barcodes. For the same barcode at both ends this is simply
    /// the barcode's own samples; for two different barcodes it is their intersection.
    /// i5+i5, i7+i7, i5+i7 and i7+i5 of one sample all reduce to "both belong to it".
    pub fn common(&self, a: u32, b: u32) -> Owner {
        let sa = &self.seqs[a as usize].samples;
        let sb = &self.seqs[b as usize].samples;
        let mut found = None;
        let mut count = 0;
        for s in sa {
            if sb.contains(s) {
                count += 1;
                found = Some(*s);
            }
        }
        match (count, found) {
            (1, Some(s)) => Owner::One(s),
            (0, _) => Owner::Nobody,
            _ => Owner::Several,
        }
    }

    /// Sample a single barcode points to
    pub fn only(&self, a: u32) -> Owner {
        let s = &self.seqs[a as usize].samples;
        match s.len() {
            0 => Owner::Nobody,
            1 => Owner::One(s[0]),
            _ => Owner::Several,
        }
    }
}

fn output_stem(name: &str) -> String {
    let mut n = name.trim();
    for suffix in [".fastq.gz", ".fq.gz", ".fastq", ".fq"] {
        if let Some(stripped) = n.strip_suffix(suffix) {
            n = stripped;
            break;
        }
    }
    n.chars()
        .map(|c| if c.is_alphanumeric() || matches!(c, ' ' | '.' | '_' | '-') { c } else { '_' })
        .collect()
}

fn validate_seq(text: &str, label: &str, line_no: usize) -> Result<Vec<u8>, String> {
    let seq: Vec<u8> = text.trim().bytes().map(|b| b.to_ascii_uppercase()).collect();
    if seq.is_empty()
        || !seq.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
        || seq.iter().all(|&b| b == b'N')
    {
        return Err(format!(
            "{} line {}: barcode '{}' must contain only A, C, G, T or N, with at least one \
             A, C, G or T (header lines must start with '#')",
            label, line_no, text.trim()
        ));
    }
    if seq.len() > MAX_BARCODE_LEN {
        return Err(format!(
            "{} line {}: barcode '{}' is longer than {} bases",
            label, line_no, text.trim(), MAX_BARCODE_LEN
        ));
    }
    Ok(seq)
}

pub fn load(path: &Path) -> Result<BarcodeSet, String> {
    let text = fs::read_to_string(path)
        .map_err(|e| format!("cannot read barcode file {}: {}", path.display(), e))?;
    parse(&text, &path.display().to_string())
}

pub fn parse(text: &str, label: &str) -> Result<BarcodeSet, String> {
    let mut rows: Vec<(usize, Vec<&str>)> = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        rows.push((i + 1, line.split('\t').map(str::trim).collect()));
    }
    let Some((_, first)) = rows.first() else {
        return Err(format!("{}: no barcodes found", label));
    };
    let ncols = first.len();
    if ncols != 2 && ncols != 3 {
        return Err(format!(
            "{}: expected 2 tab-separated columns (barcode, name) or 3 (i5, i7, name), found {} \
             (header lines must start with '#')",
            label, ncols
        ));
    }
    let dual_index = ncols == 3;

    let mut samples: Vec<Sample> = Vec::new();
    let mut names: HashSet<String> = HashSet::new();
    // output name -> sample name; `unassigned` is lpdemux's own file
    let mut outputs: HashMap<String, String> = HashMap::from([("unassigned".to_string(), "(lpdemux)".to_string())]);
    let mut seq_index: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut seqs: Vec<(Vec<u8>, Vec<(usize, Role)>)> = Vec::new();
    let mut row_keys: HashMap<(Vec<u8>, Vec<u8>), String> = HashMap::new();

    for (line_no, cols) in &rows {
        if cols.len() != ncols {
            return Err(format!(
                "{} line {}: expected {} tab-separated columns, found {}",
                label, line_no, ncols, cols.len()
            ));
        }
        let name = cols[ncols - 1];
        if name.is_empty() {
            return Err(format!("{} line {}: sample has an empty name", label, line_no));
        }
        if !names.insert(name.to_string()) {
            return Err(format!(
                "{} line {}: name '{}' is used more than once; names must be unique",
                label, line_no, name
            ));
        }
        let stem = output_stem(name);
        if stem.is_empty() {
            return Err(format!("{} line {}: name '{}' leaves nothing to use as a file name", label, line_no, name));
        }
        for output in [stem.clone(), format!("{}.fusion", stem)] {
            if let Some(other) = outputs.insert(output.clone(), name.to_string()) {
                return Err(format!(
                    "{} line {}: names '{}' and '{}' would both write to '{}'",
                    label, line_no, other, name, output
                ));
            }
        }

        let sample = samples.len();
        let barcode_cols: Vec<(&str, Role)> = if dual_index {
            vec![(cols[0], Role::I5), (cols[1], Role::I7)]
        } else {
            vec![(cols[0], Role::Single)]
        };
        let mut row_seqs: Vec<Vec<u8>> = Vec::new();
        for (text, role) in barcode_cols {
            let seq = validate_seq(text, label, *line_no)?;
            row_seqs.push(seq.clone());
            let ix = *seq_index.entry(seq.clone()).or_insert_with(|| {
                seqs.push((seq.clone(), Vec::new()));
                seqs.len() - 1
            });
            seqs[ix].1.push((sample, role));
        }
        let key = (row_seqs[0].clone(), row_seqs.get(1).cloned().unwrap_or_default());
        if let Some(other) = row_keys.insert(key, name.to_string()) {
            return Err(format!(
                "{} line {}: '{}' has exactly the same barcode(s) as '{}'",
                label, line_no, name, other
            ));
        }
        samples.push(Sample { name: name.to_string(), stem });
    }

    let seqs = seqs
        .into_iter()
        .map(|(seq, uses)| {
            let mut owners: Vec<usize> = uses.iter().map(|u| u.0).collect();
            owners.sort_unstable();
            owners.dedup();
            let mut parts: Vec<String> = Vec::new();
            for (s, role) in &uses {
                let stem = &samples[*s].stem;
                let part = if dual_index { format!("{}.{}", stem, role.tag()) } else { stem.clone() };
                if !parts.contains(&part) {
                    parts.push(part);
                }
            }
            BarcodeSeq { seq, samples: owners, label: parts.join("+") }
        })
        .collect();

    Ok(BarcodeSet { dual_index, samples, seqs })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_barcode_file_with_and_without_header() {
        let with = parse("#Barcode\tName\nacgtacgt\tA\nGGCCGGCC\tB.fastq.gz\n", "t").unwrap();
        assert!(!with.dual_index);
        assert_eq!(with.samples.len(), 2);
        assert_eq!(with.seqs[0].seq, b"ACGTACGT");
        assert_eq!(with.samples[1].stem, "B"); // extension stripped
        assert_eq!(with.seqs[1].label, "B");
        let without = parse("ACGTACGT\tA\nGGCCGGCC\tB\n", "t").unwrap();
        assert_eq!(without.seqs.len(), 2);
    }

    #[test]
    fn dual_index_file() {
        let set = parse("#i5\ti7\tname\nAAAACCCC\tGGGGTTTT\tS1\nAAAACCCC\tTTTTAAAA\tS2\n", "t").unwrap();
        assert!(set.dual_index);
        assert_eq!(set.seqs.len(), 3); // the shared i5 is stored once
        assert_eq!(set.seqs[0].samples, vec![0, 1]);
        assert_eq!(set.seqs[0].label, "S1.i5+S2.i5");
        assert_eq!(set.seqs[1].label, "S1.i7");
        assert_eq!(set.common(0, 1), Owner::One(0)); // shared i5 + S1's i7
        assert_eq!(set.common(0, 0), Owner::Several); // shared i5 on both ends: ambiguous
        assert_eq!(set.common(1, 2), Owner::Nobody); // i7 of S1 with i7 of S2
        assert_eq!(set.only(1), Owner::One(0));
        assert_eq!(set.only(0), Owner::Several);
    }

    #[test]
    fn rejects_bad_files() {
        let err = |t: &str| parse(t, "t").unwrap_err();
        assert!(err("Barcode\tName\nACGT\tA\n").contains("start with '#'"));
        assert!(err("ACGT\tA\nGGCC\tA\n").contains("unique"));
        assert!(err("ACGT\tA\nACGT\tB\n").contains("exactly the same"));
        assert!(err("AAAA\tCCCC\tA\nGGGG\tA\n").contains("expected 3"));
        assert!(err("AAAA\tCCCC\tGGGG\tT\tA\n").contains("expected 2"));
        assert!(err("ACGT\tA.fq\nGGCC\tA.fastq\n").contains("unique") || err("ACGT\tA.fq\nGGCC\tA.fastq\n").contains("both write"));
        assert!(err("NNNN\tA\n").contains("at least one"));
        assert!(err("#only a header\n").contains("no barcodes"));
        assert!(err("ACGT\tX\nGGCC\tX.fusion\n").contains("both write")); // X.fusion would clash with X's fusion file
        assert!(err("ACGT\tunassigned\n").contains("both write")); // reserved for unassigned reads
    }
}
