//! Read QC metrics: per-read length and mean base quality, kept for every read in a group
//! (a sample's passed reads, or the failed reads of one kind) so N50 and the median quality
//! are exact, and binned into histograms for the `--qc-file` output.
//!
//! Bins match the NBD qc_report heatmaps, so the two can be compared directly:
//! * length: log scale, 20 bins per decade, 60 bins. Bin 0 holds reads shorter than
//!   10^2.05 bp (112 bp), bin 59 reads of 10^4.95 bp (89.1 kb) or longer.
//! * quality: the read's mean quality in whole-unit bins, Q0 (holding Q < 1) to Q40
//!   (holding Q >= 40).
//!
//! A read's mean quality is the probability mean, as MinKNOW and most ONT tools report it:
//! each base's Phred score is turned into its error probability 10^(-Q/10), those are
//! averaged, and the average is turned back into a Phred score. This is lower than the
//! plain average of the Phred scores, because a few poor bases raise the read's expected
//! error rate a lot (half Q10 and half Q30 bases gives Q13.0, not Q20).

use std::fmt::Write as _;
use std::sync::LazyLock;

pub const LEN_BINS: usize = 60;
pub const LEN_PER_DECADE: u32 = 20;
/// The first bin boundary is 10^(LEN_FIRST_EDGE / LEN_PER_DECADE) bp
const LEN_FIRST_EDGE: u32 = 41;
pub const Q_BINS: usize = 41;

/// Length bin boundaries in bp: boundary k is the lower edge of bin k + 1
fn len_edges() -> Vec<f64> {
    (0..LEN_BINS as u32 - 1)
        .map(|k| 10f64.powf(f64::from(LEN_FIRST_EDGE + k) / f64::from(LEN_PER_DECADE)))
        .collect()
}

/// Error probability of each quality character (Phred+33): 10^(-Q/10). Characters below
/// '!' are treated as Q0.
static ERROR_PROB: LazyLock<[f64; 256]> = LazyLock::new(|| {
    let mut table = [0.0; 256];
    for (c, p) in table.iter_mut().enumerate() {
        let q = c.saturating_sub(33) as f64;
        *p = 10f64.powf(-q / 10.0);
    }
    table
});

/// Mean quality of a read's bases (Phred+33), × 100 and rounded: the Phred score of the
/// mean error probability of its bases
pub fn mean_quality(qual: &[u8]) -> u16 {
    if qual.is_empty() {
        return 0;
    }
    let table = &*ERROR_PROB;
    let sum: f64 = qual.iter().map(|&c| table[usize::from(c)]).sum();
    let mean_error = sum / qual.len() as f64;
    let q = -10.0 * mean_error.log10();
    (q * 100.0).round().clamp(0.0, f64::from(u16::MAX)) as u16
}

/// N50 of sorted (ascending) read lengths: the length L such that reads of length L or
/// longer hold at least half of all bases
pub fn n50(sorted: &[u32]) -> Option<u32> {
    let total: u64 = sorted.iter().map(|&l| u64::from(l)).sum();
    let mut acc = 0u64;
    for &l in sorted.iter().rev() {
        acc += u64::from(l);
        if acc * 2 >= total {
            return Some(l);
        }
    }
    None // no reads
}

/// Median of sorted (ascending) mean qualities × 100, as a Phred score
pub fn median_quality(sorted: &[u16]) -> Option<f64> {
    let n = sorted.len();
    match n {
        0 => None,
        _ if n % 2 == 1 => Some(f64::from(sorted[n / 2]) / 100.0),
        _ => Some((f64::from(sorted[n / 2 - 1]) + f64::from(sorted[n / 2])) / 200.0),
    }
}

/// The length and mean quality of every read in one group
#[derive(Default, Clone)]
pub struct ReadMetrics {
    lengths: Vec<u32>,
    /// mean quality (probability mean) × 100
    quals: Vec<u16>,
}

impl ReadMetrics {
    /// Record one read from its quality string (the read's length is the string's length)
    pub fn push(&mut self, qual: &[u8]) {
        self.lengths.push(u32::try_from(qual.len()).unwrap_or(u32::MAX));
        self.quals.push(mean_quality(qual));
    }

    pub fn extend(&mut self, other: ReadMetrics) {
        self.lengths.extend(other.lengths);
        self.quals.extend(other.quals);
    }

    /// Must be called once all reads are added, before `n50` or `median_quality`
    pub fn sort(&mut self) {
        self.lengths.sort_unstable();
        self.quals.sort_unstable();
    }

    pub fn reads(&self) -> usize {
        self.lengths.len()
    }

    pub fn bases(&self) -> u64 {
        self.lengths.iter().map(|&l| u64::from(l)).sum()
    }

    pub fn n50(&self) -> Option<u32> {
        n50(&self.lengths)
    }

    pub fn median_quality(&self) -> Option<f64> {
        median_quality(&self.quals)
    }

    pub fn length_hist(&self) -> Vec<u64> {
        let edges = len_edges();
        let mut hist = vec![0u64; LEN_BINS];
        for &l in &self.lengths {
            hist[edges.partition_point(|&e| e <= f64::from(l))] += 1;
        }
        hist
    }

    pub fn quality_hist(&self) -> Vec<u64> {
        let mut hist = vec![0u64; Q_BINS];
        for &q in &self.quals {
            hist[usize::from(q / 100).min(Q_BINS - 1)] += 1;
        }
        hist
    }

    /// Several groups combined (for the "all passed" / "all failed" rows), sorted
    pub fn combined<'a>(groups: impl IntoIterator<Item = &'a ReadMetrics>) -> ReadMetrics {
        let mut all = ReadMetrics::default();
        for g in groups {
            all.lengths.extend_from_slice(&g.lengths);
            all.quals.extend_from_slice(&g.quals);
        }
        all.sort();
        all
    }
}

// ---------------------------------------------------------------------------
// JSON output (written by hand: the structure is small and fixed)
// ---------------------------------------------------------------------------

pub fn json_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn json_list<T: ToString>(values: &[T]) -> String {
    let items: Vec<String> = values.iter().map(|v| v.to_string()).collect();
    format!("[{}]", items.join(","))
}

/// One group as a JSON object; `m` must be sorted
pub fn group_json(name: &str, label: &str, m: &ReadMetrics) -> String {
    format!(
        "{{\"name\":{},\"label\":{},\"reads\":{},\"bases\":{},\"n50\":{},\"median_quality\":{},\"length\":{},\"quality\":{}}}",
        json_str(name),
        json_str(label),
        m.reads(),
        m.bases(),
        m.n50().map(|v| v.to_string()).unwrap_or_else(|| "null".to_string()),
        m.median_quality().map(|q| format!("{:.2}", q)).unwrap_or_else(|| "null".to_string()),
        json_list(&m.length_hist()),
        json_list(&m.quality_hist()),
    )
}

/// The bin definitions as JSON object members
pub fn bins_json() -> String {
    let edges = len_edges();
    let mut lower = vec!["0".to_string()];
    lower.extend(edges.iter().map(|e| format!("{:.1}", e)));
    let mut upper: Vec<String> = edges.iter().map(|e| format!("{:.1}", e)).collect();
    upper.push("null".to_string());
    let q_lower: Vec<String> = (0..Q_BINS).map(|q| q.to_string()).collect();
    let mut q_upper: Vec<String> = (1..Q_BINS).map(|q| q.to_string()).collect();
    q_upper.push("null".to_string());
    format!(
        "\"length_bins\":{{\"scale\":\"log10\",\"per_decade\":{},\"lower\":[{}],\"upper\":[{}]}},\
         \"quality_bins\":{{\"scale\":\"linear\",\"width\":1,\"lower\":[{}],\"upper\":[{}]}}",
        LEN_PER_DECADE,
        lower.join(","),
        upper.join(","),
        q_lower.join(","),
        q_upper.join(",")
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn n50_of_sorted_lengths() {
        assert_eq!(n50(&[]), None);
        assert_eq!(n50(&[100]), Some(100));
        // total 100: 40 alone is < half, 40 + 30 >= half
        assert_eq!(n50(&[10, 20, 30, 40]), Some(30));
        assert_eq!(n50(&[2, 2, 2, 2, 2, 10]), Some(10)); // 10 of 20 is exactly half
    }

    #[test]
    fn mean_quality_is_the_phred_score_of_the_mean_error_probability() {
        assert_eq!(mean_quality(b"IIII"), 4000); // 'I' = Q40
        assert_eq!(mean_quality(b"~~"), 9300); // Q93, the highest
        assert_eq!(mean_quality(b"!!"), 0); // Q0
        assert_eq!(mean_quality(b"!I"), 301); // Q0 + Q40: error (1 + 0.0001) / 2 -> Q3.01
        assert_eq!(mean_quality(b"5?I"), 2432); // Q20, Q30, Q40 -> Q24.32 (plain mean: Q30)
        assert_eq!(mean_quality(b"+++++?????"), 1297); // half Q10, half Q30 -> Q12.97
        assert_eq!(mean_quality(b""), 0);
    }

    #[test]
    fn median_of_odd_and_even_counts() {
        assert_eq!(median_quality(&[]), None);
        assert_eq!(median_quality(&[1000, 2000, 3050]), Some(20.0));
        assert_eq!(median_quality(&[1000, 2000, 3000, 4000]), Some(25.0));
    }

    fn metrics(lengths: &[usize], q: u8) -> ReadMetrics {
        let mut m = ReadMetrics::default();
        for &l in lengths {
            m.push(&vec![33 + q; l]);
        }
        m.sort();
        m
    }

    #[test]
    fn length_bins_match_the_nbd_report() {
        // bin 0: < 112.2 bp; bin 1: 112.2-125.9; 1 kb starts bin 20; >= 89.1 kb is bin 59
        let h = metrics(&[1, 112, 113, 125, 126, 999, 1000, 89_124, 89_126, 1_000_000], 10).length_hist();
        assert_eq!(h.len(), LEN_BINS);
        assert_eq!(h[0], 2); // 1, 112
        assert_eq!(h[1], 2); // 113, 125
        assert_eq!(h[2], 1); // 126
        assert_eq!(h[19], 1); // 999
        assert_eq!(h[20], 1); // 1000
        assert_eq!(h[58], 1); // 89 124
        assert_eq!(h[59], 2); // 89 126, 1 Mb
    }

    #[test]
    fn quality_bins_are_whole_phred_units_clamped_at_40() {
        let mut m = ReadMetrics::default();
        for q in [b"!!".as_slice(), b"+,", b"++", b"II", b"JJ", b"~~"] {
            m.push(q); // Q0, Q10.5, Q10, Q40, Q41, Q93
        }
        let h = m.quality_hist();
        assert_eq!(h.len(), Q_BINS);
        assert_eq!((h[0], h[10], h[40]), (1, 2, 3));
    }

    #[test]
    fn json_strings_are_escaped() {
        assert_eq!(json_str("a\"b\\c\nd\u{1}"), "\"a\\\"b\\\\c\\nd\\u0001\"");
    }

    #[test]
    fn combined_groups_are_sorted() {
        let all = ReadMetrics::combined([&metrics(&[300], 20), &metrics(&[100, 200], 10)]);
        assert_eq!((all.reads(), all.bases(), all.n50()), (3, 600, Some(300))); // 300 alone is half
        assert_eq!(all.median_quality(), Some(10.0));
    }
}
