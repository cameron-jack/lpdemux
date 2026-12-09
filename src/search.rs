//! Barcode search and read classification.
//!
//! Default mode looks for each barcode as given (fwd) in the left window and as its
//! reverse complement (rc) in the right window. A read is *allowed* when the barcodes
//! at the two ends both belong to one sample, which covers i5 + i5 rc, i7 + i7 rc,
//! i5 + i7 rc and i7 + i5 rc. With `single_end`, one barcode on its own is also allowed
//! (barcode + none, none + barcode rc).
//!
//! `everything` mode searches all four orientations (fwd, rc, rev, comp) in both windows
//! and reports whatever is found, with no acceptance rules.
//!
//! Matching is approximate (Myers bit-parallel, as ReadChop): allowed edits are
//! floor(barcode length x error rate), ignoring leading/trailing N. The best hit in a
//! window has the lowest edit distance. Barcodes tied on distance are resolved by the other
//! end (a pair forming an allowed combination wins), then by closeness to the read end,
//! then by file order.

use crate::barcodes::{BarcodeSeq, BarcodeSet, Owner};
use aho_corasick::AhoCorasick;
use bio::pattern_matching::myers::{Myers, MyersBuilder};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    Fwd,
    Rc,
    Rev,
    Comp,
}

impl Kind {
    pub const ALL: [Kind; 4] = [Kind::Fwd, Kind::Rc, Kind::Rev, Kind::Comp];

    pub fn tag(self) -> &'static str {
        match self {
            Kind::Fwd => "fwd",
            Kind::Rc => "rc",
            Kind::Rev => "rev",
            Kind::Comp => "comp",
        }
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other, // N
    }
}

pub fn variant_seq(seq: &[u8], kind: Kind) -> Vec<u8> {
    match kind {
        Kind::Fwd => seq.to_vec(),
        Kind::Rc => seq.iter().rev().map(|&b| complement(b)).collect(),
        Kind::Rev => seq.iter().rev().copied().collect(),
        Kind::Comp => seq.iter().map(|&b| complement(b)).collect(),
    }
}

/// A barcode (index into `BarcodeSet::seqs`) found in a given orientation
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Hit {
    pub seq: u32,
    pub kind: Kind,
}

/// A hit with the details needed to locate it again
#[derive(Clone, Copy, Debug)]
pub struct RawHit {
    pub hit: Hit,
    pat: usize,
    dist: u8,
    edge: usize,
    end: usize,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Left,
    Right,
}

/// A set of searchable barcode orientations
#[derive(Clone)]
pub struct PatternSet {
    pats: Vec<Myers<u64>>,
    seqs: Vec<Vec<u8>>,
    max: Vec<u8>,
    info: Vec<Hit>,
    /// Exact-match automaton, built when no edits are allowed: `any` then scans the text
    /// once however many barcodes there are
    exact: Option<AhoCorasick>,
    scratch: Vec<(usize, usize, usize)>,
}

fn trimmed_len(seq: &[u8]) -> usize {
    match (seq.iter().position(|&b| b != b'N'), seq.iter().rposition(|&b| b != b'N')) {
        (Some(s), Some(e)) => e - s + 1,
        _ => 0,
    }
}

impl PatternSet {
    pub fn new(seqs: &[BarcodeSeq], kinds: &[Kind], error_rate: f32) -> Self {
        let mut set = PatternSet {
            pats: Vec::new(),
            seqs: Vec::new(),
            max: Vec::new(),
            info: Vec::new(),
            exact: None,
            scratch: Vec::new(),
        };
        for (i, bc) in seqs.iter().enumerate() {
            let max_dist = (trimmed_len(&bc.seq) as f32 * error_rate).floor() as u8;
            let mut seen: Vec<Vec<u8>> = Vec::new();
            for &kind in kinds {
                let seq = variant_seq(&bc.seq, kind);
                if seen.contains(&seq) {
                    continue; // e.g. a palindromic barcode: rc is identical to fwd
                }
                set.pats.push(MyersBuilder::new().ambig(b'N', b"ACGT").build_64(seq.clone()));
                set.seqs.push(seq.clone());
                set.max.push(max_dist);
                set.info.push(Hit { seq: i as u32, kind });
                seen.push(seq);
            }
        }
        // N in a barcode matches any base, which a plain automaton cannot express
        if !set.seqs.is_empty() && set.max.iter().all(|&m| m == 0) && !set.seqs.iter().any(|q| q.contains(&b'N')) {
            set.exact = AhoCorasick::new(&set.seqs).ok();
        }
        set
    }

    pub fn len(&self) -> usize {
        self.pats.len()
    }

    /// Every barcode tied on the lowest distance found in `text`, one hit per barcode (its
    /// hit closest to the read end), ordered closest to the read end first.
    pub fn candidates(&mut self, text: &[u8], side: Side, out: &mut Vec<RawHit>) {
        out.clear();
        let mut min_dist = u8::MAX;
        for (i, myers) in self.pats.iter_mut().enumerate() {
            // only hits at least as good as the best so far matter
            let cap = self.max[i].min(min_dist);
            let mut best: Option<(u8, usize, usize)> = None; // (distance, edge, end)
            for (end, dist) in myers.find_all_end(text, cap) {
                let edge = match side {
                    Side::Left => end,
                    Side::Right => text.len() - end,
                };
                if best.map_or(true, |b| (dist, edge) < (b.0, b.1)) {
                    best = Some((dist, edge, end));
                }
            }
            if let Some((dist, edge, end)) = best {
                if dist < min_dist {
                    min_dist = dist;
                    out.clear();
                }
                out.push(RawHit { hit: self.info[i], pat: i, dist, edge, end });
            }
        }
        out.sort_by_key(|h| (h.edge, h.pat));
    }

    /// Whether any pattern matches anywhere in `text`
    pub fn any(&mut self, text: &[u8]) -> bool {
        if text.is_empty() {
            return false;
        }
        if let Some(ac) = &self.exact {
            return ac.is_match(text);
        }
        for (myers, &max) in self.pats.iter_mut().zip(self.max.iter()) {
            if myers.find_all_end(text, max).next().is_some() {
                return true;
            }
        }
        false
    }

    /// (start, end) of a hit within `text`, end exclusive. Of all alignments within the
    /// hit's edit distance, this is the one that covers the most of the barcode
    /// (see `extent`), so that removing it leaves no barcode bases behind.
    pub fn locate(&mut self, raw: &RawHit, text: &[u8], side: Side) -> (usize, usize) {
        extent(&self.seqs[raw.pat], text, raw.end + 1, raw.dist, side, &mut self.scratch)
    }
}

/// Where a barcode lies near `end` (exclusive), allowing up to `edits` edits.
///
/// A substitution next to a repeat (or next to a matching flank base) can be explained
/// equally well by an indel, so several alignments can share the best cost and differ by a
/// base at one edge; the matcher's own traceback picks one arbitrarily. Here the choice is
/// deliberate. Among alignments within the allowed edits, prefer lowest cost, then fewest
/// indels (a substitution-only reading), then the one covering the most barcode: for a
/// left barcode the alignment ending furthest right, for a right barcode the one starting
/// furthest left, because the read is cut at the barcode's inner edge.
fn extent(
    pattern: &[u8],
    text: &[u8],
    end: usize,
    edits: u8,
    side: Side,
    scratch: &mut Vec<(usize, usize, usize)>,
) -> (usize, usize) {
    let (m, d) = (pattern.len(), edits as usize);
    let lo = end.saturating_sub(m + d);
    let hi = (end + d).min(text.len());
    let t = &text[lo.min(hi)..hi];
    let n = t.len();

    // cell = (cost, indels, start) of the best alignment of pattern[..i] ending at t[..j];
    // the pattern may start anywhere in the text. Smaller tuples win.
    type Cell = (usize, usize, usize);
    let w = n + 1;
    scratch.clear();
    scratch.resize((m + 1) * w, (0, 0, 0));
    let dp = scratch;
    for i in 1..=m {
        dp[i * w] = (i, i, 0);
    }
    for j in 0..=n {
        dp[j] = (0, 0, j);
    }
    let matches = |p: u8, c: u8| p == c || (p == b'N' && matches!(c, b'A' | b'C' | b'G' | b'T'));
    for i in 1..=m {
        for j in 1..=n {
            let diag: Cell = {
                let c = dp[(i - 1) * w + j - 1];
                (c.0 + usize::from(!matches(pattern[i - 1], t[j - 1])), c.1, c.2)
            };
            let up = dp[(i - 1) * w + j];
            let left = dp[i * w + j - 1];
            let del: Cell = (up.0 + 1, up.1 + 1, up.2);
            let ins: Cell = (left.0 + 1, left.1 + 1, left.2);
            dp[i * w + j] = diag.min(del).min(ins);
        }
    }
    let at = |j: usize| dp[m * w + j];

    // candidate ends are those near the hit whose cost is within the allowed edits
    let e = end - lo.min(end);
    let candidates = (e.saturating_sub(d)..=(e + d).min(n)).filter(|&j| at(j).0 <= d);
    let chosen = match side {
        Side::Left => candidates.min_by_key(|&j| (at(j).0, at(j).1, std::cmp::Reverse(j))),
        Side::Right => candidates.min_by_key(|&j| (at(j).0, at(j).1, at(j).2, std::cmp::Reverse(j))),
    };
    match chosen {
        Some(j) => (lo + at(j).2, lo + j),
        None => (end.saturating_sub(m), end), // not reached: the hit itself qualifies
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Config {
    pub window_left: usize,
    pub window_right: usize,
    pub single_end: bool,
    pub retain: bool,
    pub fusion: bool,
    pub everything: bool,
    pub min_length: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Outcome {
    /// No barcode at either end
    NoBarcode,
    /// Barcode(s) found, but not an allowed combination
    Disallowed,
    /// Allowed: barcodes of one sample at both ends
    Dual,
    /// Allowed: one barcode at one end (`--single-end`)
    Single,
    /// Allowed ends, but another barcode lies between the windows
    Fusion,
    /// Allowed, but nothing (or less than --min-length) left after removing barcodes
    TooShort,
    /// `--everything`: some barcode was found
    Written,
}

#[derive(Clone, Copy, Debug)]
pub struct Decision {
    pub outcome: Outcome,
    pub left: Option<Hit>,
    pub right: Option<Hit>,
    pub sample: Option<usize>,
    /// Part of the read to write (start, end), after barcode removal
    pub keep: (usize, usize),
}

/// (end of left window, start of right window). Overlapping windows meet in the middle.
pub fn bounds(len: usize, window_left: usize, window_right: usize) -> (usize, usize) {
    let mut left_end = window_left.min(len);
    let mut right_start = len - window_right.min(len);
    if left_end > right_start {
        let mid = (left_end + right_start) / 2;
        left_end = mid;
        right_start = mid;
    }
    (left_end, right_start)
}

/// Pick one hit per end. When barcodes tie on distance, a pair that forms an allowed
/// combination (both barcodes belong to one sample) beats one that does not, because chance
/// hits rarely agree with the barcode at the other end. Otherwise the hit closest to the
/// read end wins.
fn choose(set: &BarcodeSet, left: &[RawHit], right: &[RawHit]) -> (Option<RawHit>, Option<RawHit>) {
    match (left.first(), right.first()) {
        (None, None) => (None, None),
        (Some(l), None) => (Some(*l), None),
        (None, Some(r)) => (None, Some(*r)),
        (Some(l0), Some(r0)) => {
            if left.len() > 1 || right.len() > 1 {
                let mut best: Option<(usize, RawHit, RawHit)> = None;
                for l in left {
                    for r in right {
                        if let Owner::One(_) = set.common(l.hit.seq, r.hit.seq) {
                            let cost = l.edge + r.edge;
                            if best.map_or(true, |b| cost < b.0) {
                                best = Some((cost, *l, *r));
                            }
                        }
                    }
                }
                if let Some((_, l, r)) = best {
                    return (Some(l), Some(r));
                }
            }
            (Some(*l0), Some(*r0))
        }
    }
}

#[derive(Clone)]
pub struct Searcher {
    left: PatternSet,
    right: PatternSet,
    middle: Option<PatternSet>,
    cfg: Config,
    left_hits: Vec<RawHit>,
    right_hits: Vec<RawHit>,
}

impl Searcher {
    pub fn new(set: &BarcodeSet, cfg: Config, error_left: f32, error_right: f32, error_fusion: f32) -> Self {
        let (left, right) = if cfg.everything {
            (
                PatternSet::new(&set.seqs, &Kind::ALL, error_left),
                PatternSet::new(&set.seqs, &Kind::ALL, error_right),
            )
        } else {
            (
                PatternSet::new(&set.seqs, &[Kind::Fwd], error_left),
                PatternSet::new(&set.seqs, &[Kind::Rc], error_right),
            )
        };
        let middle = if cfg.fusion && !cfg.everything {
            Some(PatternSet::new(&set.seqs, &[Kind::Fwd, Kind::Rc], error_fusion))
        } else {
            None
        };
        Self { left, right, middle, cfg, left_hits: Vec::new(), right_hits: Vec::new() }
    }

    /// Number of barcode orientations searched at the left end
    pub fn patterns_per_end(&self) -> usize {
        self.left.len()
    }

    pub fn classify(&mut self, set: &BarcodeSet, seq: &[u8], buf: &mut Vec<u8>) -> Decision {
        buf.clear();
        buf.extend(seq.iter().map(|b| b.to_ascii_uppercase()));
        let len = buf.len();
        let (left_end, right_start) = bounds(len, self.cfg.window_left, self.cfg.window_right);

        self.left.candidates(&buf[..left_end], Side::Left, &mut self.left_hits);
        self.right.candidates(&buf[right_start..], Side::Right, &mut self.right_hits);
        let (l, r) = if self.cfg.everything {
            (self.left_hits.first().copied(), self.right_hits.first().copied())
        } else {
            choose(set, &self.left_hits, &self.right_hits)
        };

        let mut d = Decision {
            outcome: Outcome::NoBarcode,
            left: l.map(|h| h.hit),
            right: r.map(|h| h.hit),
            sample: None,
            keep: (0, len),
        };

        if self.cfg.everything {
            if l.is_some() || r.is_some() {
                d.outcome = Outcome::Written;
            }
            return d;
        }

        let owner = match (l, r) {
            (None, None) => return d,
            (Some(a), Some(b)) => set.common(a.hit.seq, b.hit.seq),
            (Some(h), None) | (None, Some(h)) => {
                if self.cfg.single_end {
                    set.only(h.hit.seq)
                } else {
                    Owner::Nobody
                }
            }
        };
        let Owner::One(sample) = owner else {
            d.outcome = Outcome::Disallowed;
            return d;
        };
        d.sample = Some(sample);
        d.outcome = if l.is_some() && r.is_some() { Outcome::Dual } else { Outcome::Single };

        // Fusion / chimera: any valid barcode (either orientation) between the windows.
        // Such reads are written untouched, barcodes included.
        if let Some(middle) = self.middle.as_mut() {
            if middle.any(&buf[left_end..right_start]) {
                d.outcome = Outcome::Fusion;
                return d;
            }
        }

        if !self.cfg.retain {
            let start = match l {
                Some(h) => self.left.locate(&h, &buf[..left_end], Side::Left).1,
                None => 0,
            };
            let end = match r {
                Some(h) => right_start + self.right.locate(&h, &buf[right_start..], Side::Right).0,
                None => len,
            };
            d.keep = (start, end.max(start));
        }
        if d.keep.1 - d.keep.0 < self.cfg.min_length {
            d.outcome = Outcome::TooShort;
        }
        d
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::barcodes::parse;

    // Distinct 12-mers; with error rate 0 only exact matches count, so tests are deterministic
    const A5: &str = "AAGGTTCCAAGG";
    const A7: &str = "CCTTAAGGCCTT";
    const B5: &str = "GATCCTAGGACT";
    const B7: &str = "TTGACCAGTTCA";
    const FLANK: &str = "GTCAG";
    const INSERT: &str = "ACACGTGTCATGCATCGATTAGCATGCAAGTCGTACGATCGTAGCTAGTCGATGCATCGATGCATGCCATGAC\
                          TTAGCATCGATCAGTCGATGCTAGTCAGCATGACTAGTCATGCATCGAGTCATGCAGTCACGTATGCATGCA\
                          GTCATGCATTGACGATCGATGCATCGATGACTGCATGCATGCTAGTAGCTAGTCAGCTAGTCGACTGATGC";

    fn rc(s: &str) -> String {
        String::from_utf8(variant_seq(s.as_bytes(), Kind::Rc)).unwrap()
    }

    fn dual_set() -> BarcodeSet {
        parse(&format!("#i5\ti7\tname\n{A5}\t{A7}\tA\n{B5}\t{B7}\tB\n"), "t").unwrap()
    }

    fn cfg() -> Config {
        Config { window_left: 40, window_right: 40, single_end: false, retain: false, fusion: false, everything: false, min_length: 1 }
    }

    fn run(set: &BarcodeSet, cfg: Config, read: &str) -> Decision {
        let mut s = Searcher::new(set, cfg, 0.0, 0.0, 0.0);
        s.classify(set, read.as_bytes(), &mut Vec::new())
    }

    fn read(left: &str, middle: &str, right: &str) -> String {
        format!("{FLANK}{left}{middle}{right}{FLANK}")
    }

    #[test]
    fn four_allowed_combinations_reach_the_same_sample() {
        let set = dual_set();
        for (l, r, what) in [
            (A5, rc(A5), "i5 + i5 rc"),
            (A7, rc(A7), "i7 + i7 rc"),
            (A5, rc(A7), "i5 + i7 rc"),
            (A7, rc(A5), "i7 + i5 rc"),
        ] {
            let d = run(&set, cfg(), &read(l, INSERT, &r));
            assert_eq!(d.outcome, Outcome::Dual, "{}", what);
            assert_eq!(d.sample, Some(0), "{}", what);
        }
    }

    #[test]
    fn combinations_across_samples_or_wrong_orientation_are_not_allowed() {
        let set = dual_set();
        // sample A's i5 with sample B's i7: index hopping / mixing
        assert_eq!(run(&set, cfg(), &read(A5, INSERT, &rc(B7))).outcome, Outcome::Disallowed);
        // right-hand barcode not reverse-complemented
        let d = run(&set, cfg(), &read(A5, INSERT, A7));
        assert_eq!((d.outcome, d.left.is_some(), d.right.is_some()), (Outcome::Disallowed, true, false));
        // nothing at all
        assert_eq!(run(&set, cfg(), &read("", INSERT, "")).outcome, Outcome::NoBarcode);
    }

    #[test]
    fn single_end_needs_the_option() {
        let set = dual_set();
        for (l, r) in [(A7.to_string(), String::new()), (A5.to_string(), String::new()), (String::new(), rc(A7)), (String::new(), rc(A5))] {
            let r1 = read(&l, INSERT, &r);
            let off = run(&set, cfg(), &r1);
            assert_eq!(off.outcome, Outcome::Disallowed);
            let on = run(&set, Config { single_end: true, ..cfg() }, &r1);
            assert_eq!((on.outcome, on.sample), (Outcome::Single, Some(0)));
        }
    }

    #[test]
    fn barcodes_are_removed_by_default_and_kept_with_retain() {
        let set = dual_set();
        let r = read(A5, INSERT, &rc(A7));
        let d = run(&set, cfg(), &r);
        assert_eq!(&r[d.keep.0..d.keep.1], INSERT);

        let d = run(&set, Config { retain: true, ..cfg() }, &r);
        assert_eq!(d.keep, (0, r.len()));

        // single-end: only the found end is cut
        let r = read(A5, INSERT, "");
        let d = run(&set, Config { single_end: true, ..cfg() }, &r);
        assert_eq!(&r[d.keep.0..d.keep.1], format!("{INSERT}{FLANK}"));
    }

    #[test]
    fn nothing_left_after_trimming_is_too_short() {
        let set = dual_set();
        let d = run(&set, cfg(), &read(A5, "", &rc(A7)));
        assert_eq!(d.outcome, Outcome::TooShort);
        let d = run(&set, Config { min_length: 100, ..cfg() }, &read(A5, INSERT, &rc(A7)));
        assert_eq!(d.outcome, Outcome::Dual); // INSERT is longer than 100
        let d = run(&set, Config { min_length: 1000, ..cfg() }, &read(A5, INSERT, &rc(A7)));
        assert_eq!(d.outcome, Outcome::TooShort);
    }

    #[test]
    fn fusion_is_a_valid_barcode_between_the_windows() {
        let set = dual_set();
        let fused = format!("{}{}{}{}{}", &INSERT[..120], rc(A7), B5, &INSERT[120..], "");
        let r = read(A5, &fused, &rc(A7));
        let off = run(&set, cfg(), &r);
        assert_eq!(off.outcome, Outcome::Dual);

        let on = run(&set, Config { fusion: true, ..cfg() }, &r);
        assert_eq!((on.outcome, on.sample), (Outcome::Fusion, Some(0)));
        assert_eq!(on.keep, (0, r.len()), "fusion reads keep their barcodes");

        // a clean read is not a fusion
        let clean = run(&set, Config { fusion: true, ..cfg() }, &read(A5, INSERT, &rc(A7)));
        assert_eq!(clean.outcome, Outcome::Dual);
        // the same sample's barcode alone in the middle is also a fusion
        let same = format!("{}{}{}", &INSERT[..100], A5, &INSERT[100..]);
        let d = run(&set, Config { fusion: true, ..cfg() }, &read(A5, &same, &rc(A7)));
        assert_eq!(d.outcome, Outcome::Fusion);
    }

    #[test]
    fn single_barcode_mode_wants_the_same_barcode_at_both_ends() {
        let set = parse(&format!("{A5}\tA\n{B5}\tB\n"), "t").unwrap();
        let d = run(&set, cfg(), &read(A5, INSERT, &rc(A5)));
        assert_eq!((d.outcome, d.sample), (Outcome::Dual, Some(0)));
        let d = run(&set, cfg(), &read(B5, INSERT, &rc(B5)));
        assert_eq!((d.outcome, d.sample), (Outcome::Dual, Some(1)));
        assert_eq!(run(&set, cfg(), &read(A5, INSERT, &rc(B5))).outcome, Outcome::Disallowed);
        let d = run(&set, Config { single_end: true, ..cfg() }, &read("", INSERT, &rc(B5)));
        assert_eq!((d.outcome, d.sample), (Outcome::Single, Some(1)));
    }

    #[test]
    fn shared_barcode_is_ambiguous_unless_the_other_end_decides() {
        let set = parse(&format!("{A5}\t{A7}\tA\n{A5}\t{B7}\tB\n"), "t").unwrap();
        // i5 + i5 rc: both samples fit
        assert_eq!(run(&set, cfg(), &read(A5, INSERT, &rc(A5))).outcome, Outcome::Disallowed);
        // i5 + i7 rc of B: only B fits
        let d = run(&set, cfg(), &read(A5, INSERT, &rc(B7)));
        assert_eq!((d.outcome, d.sample), (Outcome::Dual, Some(1)));
        // single-end on the shared i5 is ambiguous, on a private i7 it is not
        let single = Config { single_end: true, ..cfg() };
        assert_eq!(run(&set, single, &read(A5, INSERT, "")).outcome, Outcome::Disallowed);
        assert_eq!(run(&set, single, &read(A7, INSERT, "")).sample, Some(0));
    }

    #[test]
    fn everything_reports_every_orientation() {
        let set = dual_set();
        let rev: String = A5.chars().rev().collect();
        let d = run(&set, Config { everything: true, ..cfg() }, &read(&rev, INSERT, &rc(A7)));
        assert_eq!(d.outcome, Outcome::Written);
        assert_eq!(d.left.unwrap().kind, Kind::Rev);
        assert_eq!(d.right.unwrap().kind, Kind::Rc);
        assert_eq!(d.keep, (0, read(&rev, INSERT, &rc(A7)).len()), "everything never trims");
    }

    #[test]
    fn mismatches_follow_the_error_rate() {
        let set = parse(&format!("{A5}\tA\n"), "t").unwrap();
        let mut s = Searcher::new(&set, cfg(), 0.2, 0.2, 0.0); // 12 x 0.2 -> 2 edits
        let mut buf = Vec::new();
        let two = "AAGCTTCCTAGG"; // 2 substitutions from A5
        let r = read(two, INSERT, &rc(A5));
        assert_eq!(s.classify(&set, r.as_bytes(), &mut buf).outcome, Outcome::Dual);
        // 3 substitutions: the left barcode is missed, leaving one end, which needs --single-end
        let three = "AAGCTTCGTAGG";
        let r = read(three, INSERT, &rc(A5));
        assert_eq!(s.classify(&set, r.as_bytes(), &mut buf).outcome, Outcome::Disallowed);
    }

    #[test]
    fn windows_never_overlap() {
        assert_eq!(bounds(1000, 400, 400), (400, 600));
        assert_eq!(bounds(500, 400, 400), (250, 250)); // windows [0,400) and [100,500) meet at 250
        assert_eq!(bounds(1000, 400, 100), (400, 900));
        assert_eq!(bounds(0, 400, 400), (0, 0));
    }

    #[test]
    fn variants_are_fwd_rc_rev_comp() {
        let s = b"AACGTN";
        assert_eq!(variant_seq(s, Kind::Fwd), b"AACGTN");
        assert_eq!(variant_seq(s, Kind::Rc), b"NACGTT");
        assert_eq!(variant_seq(s, Kind::Rev), b"NTGCAA");
        assert_eq!(variant_seq(s, Kind::Comp), b"TTGCAN");
    }

    #[test]
    fn cut_is_exact_for_a_substitution_at_any_barcode_position() {
        // 12 x 0.1 allows one edit; every position and base is tried, on both ends
        // includes the first/last base and substitutions beside repeats (AAGG... / ...CCAA)
        for (bc, name) in [(A5, "A5"), (A7, "A7"), (B5, "B5"), (B7, "B7")] {
            let set = parse(&format!("{bc}\tA\n"), "t").unwrap();
            let config = Config { window_left: 80, window_right: 80, ..cfg() };
            let mut s = Searcher::new(&set, config, 0.1, 0.1, 0.0); // 12 x 0.1 -> 1 edit
            let mut state: u64 = 12345;
            let mut rnd = |n: usize| -> String {
                (0..n)
                    .map(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                        b"ACGT"[((state >> 33) % 4) as usize] as char
                    })
                    .collect()
            };
            let (mut total, mut wrong) = (0, Vec::new());
            for k in 0..12 {
                for alt in ['A', 'C', 'G', 'T'] {
                    if bc.as_bytes()[k] as char == alt {
                        continue;
                    }
                    for _ in 0..100 {
                        let mut left: Vec<char> = bc.chars().collect();
                        left[k] = alt;
                        let left: String = left.into_iter().collect();
                        let mut right: Vec<char> = rc(bc).chars().collect();
                        right[11 - k] = alt;
                        let right: String = right.into_iter().collect();
                        let (fl, ins, fr) = (rnd(20), rnd(300), rnd(20));
                        let r = format!("{fl}{left}{ins}{right}{fr}");
                        let d = s.classify(&set, r.as_bytes(), &mut Vec::new());
                        total += 1;
                        let want = (fl.len() + 12, fl.len() + 12 + ins.len());
                        if d.outcome != Outcome::Dual || d.keep != want {
                            wrong.push(format!("{name} k={k} {alt}: {:?} {:?} want {:?} ({left} ... {right})", d.outcome, d.keep, want));
                        }
                    }
                }
            }
            // A chance hit inside the random flank can tie with a mismatched true barcode and
            // sit closer to the read end (about 1 in 3,000 here); anything above that is a bug.
            assert!(wrong.len() * 1000 <= total, "{} of {} cuts wrong, e.g. {:?}", wrong.len(), total, &wrong[..wrong.len().min(3)]);
        }
    }

    #[test]
    fn tied_barcodes_are_resolved_by_the_other_end() {
        let set = dual_set();
        // right window holds A's i7 rc (the real one) and, nearer the read end, B's i5 rc.
        // Both are exact. Closeness to the end alone would pick B and reject the read.
        let r = format!("{FLANK}{A5}{INSERT}{}{}{}{FLANK}", rc(A7), "GTCAGTC", rc(B5));
        let d = run(&set, cfg(), &r);
        assert_eq!((d.outcome, d.sample), (Outcome::Dual, Some(0)));
        assert_eq!(d.right.map(|h| set.seqs[h.seq as usize].label.clone()), Some("A.i7".to_string()));
        assert_eq!(&r[d.keep.0..d.keep.1], INSERT, "everything from the chosen barcode outward is removed");
        // a genuine cross-sample read stays rejected: nothing ties, so nothing is overridden
        assert_eq!(run(&set, cfg(), &read(A5, INSERT, &rc(B5))).outcome, Outcome::Disallowed);
    }
}
