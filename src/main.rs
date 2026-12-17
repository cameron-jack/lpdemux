//! lpdemux - demultiplex LongPlex reads by the barcodes at the two ends of each read.
//!
//! Threading: one pool of `--threads` threads, each of which can do any of the work
//! (see `sched.rs`):
//!
//!   read (gunzip a batch) ──► process (search, trim, count, stage) ──► compress ──► write
//!
//! The scheduler sends threads to wherever work is piling up, so no fixed split between
//! reading, searching and writing has to be chosen. Reads travel in reusable batches of a
//! few thousand. Formatted output collects in a staging buffer per file; each full buffer
//! is compressed as an independent gzip member by whichever thread filled it, so even a
//! single large output file is compressed on many threads. One thread at a time reads a
//! given input file or writes a given output file.
//! Reads are processed in parallel, so the order of reads within an output file is not
//! guaranteed to match the input order.
//!
//! To show bottlenecks, every thread records the time it spends reading, searching,
//! compressing, writing and idle; the shares are reported at the end.

mod barcodes;
mod fastq;
mod inputs;
mod output;
mod qc;
mod sched;
mod search;

use barcodes::BarcodeSet;
use clap::Parser;
use fastq::{Batch, FastqFile};
use output::{Outputs, Slot};
use qc::ReadMetrics;
use sched::{Sched, Task, Timing};
use search::{Config, Decision, Hit, Outcome, Searcher};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::process;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};

/// A batch ends at this many reads or this many bytes, whichever comes first
const BATCH_READS: usize = 4_000;
const BATCH_BYTES: usize = 4 << 20;

/// A file's staged output is compressed once it reaches this size; smaller when there are
/// many output files, so staging memory stays bounded (at most files × this)
const STAGE_BYTES: usize = 1 << 20;
const STAGE_BYTES_MANY: usize = 256 << 10;
const MANY_FILES: usize = 64;

/// Threads write first when this much compressed output is waiting for disk
const WRITE_HIGH: usize = 64 << 20;

#[derive(Parser, Debug)]
#[command(
    version,
    about = "Demultiplex LongPlex reads by the barcodes at each end of the read",
    long_about = "Demultiplex LongPlex reads by the barcodes at each end of the read.\n\n\
Barcode file (tab-separated, '#' lines ignored):\n  \
2 columns: barcode, name                 one barcode per sample\n  \
3 columns: i5 barcode, i7 barcode, name  dual-index samples\n\
`name` is the output file name / prefix.\n\n\
Allowed combinations (left end + right end, right end = reverse complement):\n  \
i5 + i5 rc, i7 + i7 rc, i5 + i7 rc, i7 + i5 rc  (both barcodes must belong to one sample)\n  \
with --single-end also: i5 + none, i7 + none, none + i5 rc, none + i7 rc\n\
With a 2-column file the same barcode must be found at both ends.\n\n\
Threads: one pool; each thread reads, searches, compresses or writes, wherever work is\n\
piling up. A single input file is read by one thread at a time, so several files read faster.\n\
Reads are processed in parallel, so read order within an output file may differ from the input."
)]
struct Args {
    /// Input FASTQ / FASTQ.GZ files, directories (their .fastq/.fq/.fastq.gz/.fq.gz files, not
    /// searched recursively) or wildcard patterns such as 'reads/*.fq.gz'
    #[arg(short, long, num_args = 1.., required = true, value_name = "FILE")]
    inputs: Vec<PathBuf>,

    /// Barcode file: 2 columns (barcode, name) or 3 columns (i5, i7, name)
    #[arg(short, long, value_name = "FILE")]
    barcodes: PathBuf,

    /// Output directory
    #[arg(short, long, default_value = "lpdemux_out")]
    outdir: PathBuf,

    /// Threads (at least 1; default: all available). Each thread reads, searches, compresses
    /// or writes, wherever work is piling up
    #[arg(short, long, value_name = "N", value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..))]
    threads: Option<usize>,

    /// Search window at each end, in bases: one value for both, or LEFT,RIGHT
    #[arg(short, long, value_delimiter = ',', default_values_t = [400usize, 400usize], value_name = "LEFT,RIGHT")]
    window: Vec<usize>,

    /// Allowed errors as a fraction of barcode length (0-0.5): one value, or LEFT,RIGHT
    #[arg(short = 'e', long, value_delimiter = ',', default_values_t = [0.2f32, 0.2f32], value_name = "LEFT,RIGHT")]
    error_rate: Vec<f32>,

    /// Keep the barcodes in the written reads (by default they are removed)
    #[arg(short = 'r', long)]
    retain_barcodes: bool,

    /// Also allow a barcode at one end only (barcode + none, none + barcode rc)
    #[arg(short = 's', long)]
    single_end: bool,

    /// Write every barcode combination found (all orientations) to its own file, as
    /// barcode_sorter does. Reads are written untrimmed and no combination is rejected.
    #[arg(short = 'E', long)]
    everything: bool,

    /// Write every read that is not written to a sample or fusion file (no barcode, a
    /// disallowed combination, or too short after barcode removal) to unassigned.fastq.gz,
    /// untouched. Then every input read appears in exactly one output file
    #[arg(short = 'u', long)]
    unassigned: bool,

    /// Detect fusion/chimeric reads: an allowed read with another valid barcode (either
    /// orientation) between the two windows. Written to <name>.fusion.fastq with barcodes kept
    #[arg(short = 'f', long)]
    fusion: bool,

    /// Allowed errors for the fusion search (fraction of barcode length, 0-0.5). Keep this
    /// low: the search covers the whole middle of every read, so chance hits rise quickly
    #[arg(long = "fusion-error-rate", visible_alias = "fe", default_value_t = 0.0)]
    fusion_error_rate: f32,

    /// Write the count of every barcode combination observed to this file
    #[arg(short = 'c', long, value_name = "FILE")]
    counts_file: Option<PathBuf>,

    /// Also save the summary statistics to this file
    #[arg(short = 'S', long, value_name = "FILE")]
    stats_file: Option<PathBuf>,

    /// Write read length and mean quality histograms of passed reads (per sample) and
    /// failed reads (per reason) to this JSON file; make a report from it with
    /// lpdemux_qc_report.py
    #[arg(short = 'Q', long, value_name = "FILE")]
    qc_file: Option<PathBuf>,

    /// Discard reads shorter than this after barcode removal
    #[arg(short, long, default_value_t = 100)]
    min_length: usize,

    /// Write plain .fastq instead of .fastq.gz
    #[arg(long)]
    uncompress: bool,
}

// ---------------------------------------------------------------------------
// Shared definitions
// ---------------------------------------------------------------------------

type ComboKey = (Option<Hit>, Option<Hit>);
type CountKey = (Option<Hit>, Option<Hit>, Outcome, Option<usize>);

/// Which output file a read goes to
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Target {
    Sample(usize),
    Fusion(usize),
    Combo(ComboKey),
    Unassigned,
}

#[derive(Clone, Copy)]
struct Opts {
    /// write no-barcode reads to unassigned.fastq (always, with --everything)
    unassigned: bool,
}

/// Output file names that are fixed once the barcode file is read
struct Stems {
    sample: Vec<String>,
    fusion: Vec<String>,
}

struct Shared<'a> {
    set: &'a BarcodeSet,
    stems: &'a Stems,
    opts: Opts,
    done: &'a AtomicU64,
    outputs: &'a Outputs,
    inputs: &'a [PathBuf],
    /// collect failed-read metrics for --qc-file
    qc: bool,
}

/// Kinds of failed read, for the QC histograms: (key, label)
const FAIL_KINDS: [(&str, &str); 4] = [
    ("disallowed", "Disallowed combination"),
    ("too_short", "Too short"),
    ("no_barcode", "No barcode"),
    ("fusion", "Fusion / chimera"),
];
const FAIL_DISALLOWED: usize = 0;
const FAIL_TOO_SHORT: usize = 1;
const FAIL_NO_BARCODE: usize = 2;
const FAIL_FUSION: usize = 3;

#[derive(Default)]
struct Stats {
    total: u64,
    /// every base of every input read
    total_bases: u64,
    /// bases in the output files of allowed reads (after any barcode removal)
    dual_bases: u64,
    single_bases: u64,
    /// fusion reads are written untouched, so this is their full length
    fusion_bases: u64,
    dual: u64,
    single: u64,
    disallowed: u64,
    fusion: u64,
    no_barcode: u64,
    too_short: u64,
    // --everything only
    both_ends: u64,
    one_end: u64,
}

/// What one pool thread counted; merged at the end so no counter is shared while running
struct Local {
    stats: Stats,
    /// per sample: dual, single, fusion
    per_sample: Vec<[u64; 3]>,
    /// the same split, in bases written
    per_sample_bases: Vec<[u64; 3]>,
    /// per sample, the length and mean quality of every read written to the sample file
    /// (dual + single end, as written); sorted by `sort_read_metrics` after merging
    sample_reads: Vec<ReadMetrics>,
    /// failed reads (whole read), per kind in `FAIL_KINDS`; only filled for --qc-file
    failed_reads: [ReadMetrics; FAIL_KINDS.len()],
    /// reads, and the output stem they went to
    counts: HashMap<CountKey, (u64, Option<String>)>,
    combos: HashMap<ComboKey, String>,
}

impl Local {
    fn new(samples: usize) -> Self {
        Self {
            stats: Stats::default(),
            per_sample: vec![[0; 3]; samples],
            per_sample_bases: vec![[0; 3]; samples],
            sample_reads: vec![ReadMetrics::default(); samples],
            failed_reads: Default::default(),
            counts: HashMap::new(),
            combos: HashMap::new(),
        }
    }

    fn merge(&mut self, o: Local) {
        let (a, b) = (&mut self.stats, o.stats);
        a.total += b.total;
        a.total_bases += b.total_bases;
        a.dual_bases += b.dual_bases;
        a.single_bases += b.single_bases;
        a.fusion_bases += b.fusion_bases;
        a.dual += b.dual;
        a.single += b.single;
        a.disallowed += b.disallowed;
        a.fusion += b.fusion;
        a.no_barcode += b.no_barcode;
        a.too_short += b.too_short;
        a.both_ends += b.both_ends;
        a.one_end += b.one_end;
        for (x, y) in self.per_sample.iter_mut().zip(o.per_sample) {
            for k in 0..3 {
                x[k] += y[k];
            }
        }
        for (x, y) in self.per_sample_bases.iter_mut().zip(o.per_sample_bases) {
            for k in 0..3 {
                x[k] += y[k];
            }
        }
        for (x, y) in self.sample_reads.iter_mut().zip(o.sample_reads) {
            x.extend(y);
        }
        for (x, y) in self.failed_reads.iter_mut().zip(o.failed_reads) {
            x.extend(y);
        }
        for (key, (reads, stem)) in o.counts {
            self.counts.entry(key).or_insert((0, stem)).0 += reads;
        }
        self.combos.extend(o.combos);
    }
}

impl Local {
    /// Sort every group's read metrics, ready for N50, medians and histograms
    fn sort_read_metrics(&mut self) {
        self.sample_reads.iter_mut().chain(self.failed_reads.iter_mut()).for_each(ReadMetrics::sort);
    }
}

fn end_label(set: &BarcodeSet, hit: Option<Hit>) -> String {
    match hit {
        Some(h) => format!("{}.{}", set.seqs[h.seq as usize].label, h.kind.tag()),
        None => "none".to_string(),
    }
}

/// Output stem of a target; `--everything` combinations are named after their barcodes,
/// e.g. `A.i5.fwd__A.i7.rc`
fn stem_of(t: Target, stems: &Stems, combos: &mut HashMap<ComboKey, String>, set: &BarcodeSet) -> String {
    match t {
        Target::Sample(s) => stems.sample[s].clone(),
        Target::Fusion(s) => stems.fusion[s].clone(),
        Target::Unassigned => "unassigned".to_string(),
        Target::Combo(key) => combos
            .entry(key)
            .or_insert_with(|| format!("{}__{}", end_label(set, key.0), end_label(set, key.1)))
            .clone(),
    }
}

/// (where the read goes, whether barcodes are removed from it)
fn target_of(d: &Decision, opts: Opts) -> Option<(Target, bool)> {
    match d.outcome {
        Outcome::Dual | Outcome::Single => d.sample.map(|s| (Target::Sample(s), true)),
        Outcome::Fusion => d.sample.map(|s| (Target::Fusion(s), false)),
        Outcome::Written => Some((Target::Combo((d.left, d.right)), false)),
        Outcome::NoBarcode | Outcome::Disallowed | Outcome::TooShort => {
            if opts.unassigned {
                Some((Target::Unassigned, false))
            } else {
                None
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Pipeline stages
// ---------------------------------------------------------------------------

/// Stops the run if a pool thread panics, so the other threads do not wait for it forever
struct PanicGuard<'a>(&'a Sched);

impl Drop for PanicGuard<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.fail("a thread panicked".to_string());
        }
    }
}

/// One pool thread: run whatever task the scheduler gives it until the run ends. Returns
/// what it counted and how it spent its time.
fn pool_thread(sched: &Sched, sh: &Shared, mut searcher: Searcher) -> (Local, Timing) {
    let _guard = PanicGuard(sched);
    let start = Instant::now();
    let mut t = Timing::default();
    let mut local = Local::new(sh.set.samples.len());
    let mut ctx = Ctx { buf: Vec::new(), out: HashMap::new(), slots: HashMap::new() };
    let outputs = || sh.outputs.len();
    loop {
        match sched.next_task(&mut t, &outputs) {
            Task::Exit => break,
            Task::Read { input, file, mut batch } => {
                let begin = Instant::now();
                let result = match file {
                    Some(f) => Ok(f),
                    None => FastqFile::open(&sh.inputs[input]),
                }
                .and_then(|mut f| f.fill(&mut batch, BATCH_READS, BATCH_BYTES).map(|_| f));
                t.read += begin.elapsed();
                match result {
                    Ok(f) => sched.finish_read(input, f, batch),
                    Err(e) => sched.fail(e),
                }
            }
            Task::Process(batch) => match process_batch(&batch, sh, &mut searcher, &mut ctx, &mut local, &mut t) {
                Ok(blocks) => sched.finish_process(batch, blocks),
                Err(e) => sched.fail(e),
            },
            Task::Flush(id) => {
                let begin = Instant::now();
                let slot = sh.outputs.slot_by_id(id);
                let raw = sh.outputs.take_stage(&slot);
                let block = if raw.is_empty() { Ok(raw) } else { sh.outputs.compress(&slot, raw) };
                t.compress += begin.elapsed();
                match block {
                    Ok(b) => sched.finish_flush(id, b),
                    Err(e) => sched.fail(e),
                }
            }
            Task::Write { file, blocks } => {
                let begin = Instant::now();
                let slot = sh.outputs.slot_by_id(file);
                let result = sh.outputs.write(&slot, &blocks);
                t.write += begin.elapsed();
                match result {
                    Ok(()) => sched.finish_write(file, blocks.iter().map(Vec::len).sum()),
                    Err(e) => sched.fail(e),
                }
            }
        }
    }
    t.total = start.elapsed();
    (local, t)
}

/// A pool thread's reusable working space
struct Ctx {
    /// upper-cased read sequence
    buf: Vec<u8>,
    /// this batch's formatted output, per file
    out: HashMap<Target, Vec<u8>>,
    /// output files already looked up
    slots: HashMap<Target, Arc<Slot>>,
}

/// Search, classify and trim each read of a batch, count it, and add the formatted output
/// to each file's staging buffer. Staging buffers that fill up are compressed here; the
/// compressed blocks are returned as (file, block).
fn process_batch(
    batch: &Batch,
    sh: &Shared,
    searcher: &mut Searcher,
    ctx: &mut Ctx,
    local: &mut Local,
    t: &mut Timing,
) -> Result<Vec<(usize, Vec<u8>)>, String> {
    let begin = Instant::now();
    for rec in batch.iter() {
        let d = searcher.classify(sh.set, rec.seq(), &mut ctx.buf);
        let target = target_of(&d, sh.opts);

        if let Some((t, trimmed)) = target {
            let keep = if trimmed { d.keep } else { (0, rec.len()) };
            rec.append(keep, ctx.out.entry(t).or_default());
        }

        let entry = local
            .counts
            .entry((d.left, d.right, d.outcome, d.sample))
            .or_insert_with(|| (0, target.map(|(t, _)| stem_of(t, sh.stems, &mut local.combos, sh.set))));
        entry.0 += 1;

        let s = &mut local.stats;
        s.total += 1;
        s.total_bases += rec.len() as u64;
        let kept = (d.keep.1 - d.keep.0) as u64;
        match d.outcome {
            Outcome::Dual => {
                let i = d.sample.expect("allowed reads have a sample");
                s.dual += 1;
                s.dual_bases += kept;
                local.per_sample[i][0] += 1;
                local.per_sample_bases[i][0] += kept;
                local.sample_reads[i].push(&rec.qual()[d.keep.0..d.keep.1]);
            }
            Outcome::Single => {
                let i = d.sample.expect("allowed reads have a sample");
                s.single += 1;
                s.single_bases += kept;
                local.per_sample[i][1] += 1;
                local.per_sample_bases[i][1] += kept;
                local.sample_reads[i].push(&rec.qual()[d.keep.0..d.keep.1]);
            }
            Outcome::Fusion => {
                let i = d.sample.expect("fusion reads have a sample");
                let all = rec.len() as u64; // written untouched
                s.fusion += 1;
                s.fusion_bases += all;
                local.per_sample[i][2] += 1;
                local.per_sample_bases[i][2] += all;
                if sh.qc {
                    local.failed_reads[FAIL_FUSION].push(rec.qual());
                }
            }
            Outcome::Disallowed => {
                s.disallowed += 1;
                if sh.qc {
                    local.failed_reads[FAIL_DISALLOWED].push(rec.qual());
                }
            }
            Outcome::NoBarcode => {
                s.no_barcode += 1;
                if sh.qc {
                    local.failed_reads[FAIL_NO_BARCODE].push(rec.qual());
                }
            }
            Outcome::TooShort => {
                s.too_short += 1;
                if sh.qc {
                    local.failed_reads[FAIL_TOO_SHORT].push(rec.qual());
                }
            }
            Outcome::Written => {
                if d.left.is_some() && d.right.is_some() {
                    s.both_ends += 1;
                } else {
                    s.one_end += 1;
                }
            }
        }
    }

    // stage one block per file; keep any that filled their file's buffer
    let mut full: Vec<(Arc<Slot>, Vec<u8>)> = Vec::new();
    for (target, data) in ctx.out.drain() {
        let slot = ctx
            .slots
            .entry(target)
            .or_insert_with(|| sh.outputs.slot(&stem_of(target, sh.stems, &mut local.combos, sh.set)))
            .clone();
        if let Some(raw) = sh.outputs.stage(&slot, data) {
            full.push((slot, raw));
        }
    }
    t.search += begin.elapsed();

    let begin = Instant::now();
    let mut blocks = Vec::with_capacity(full.len());
    for (slot, raw) in full {
        blocks.push((slot.id, sh.outputs.compress(&slot, raw)?));
    }
    t.compress += begin.elapsed();

    let n = batch.len() as u64;
    let before = sh.done.fetch_add(n, Ordering::Relaxed);
    if before / 500_000 != (before + n) / 500_000 {
        eprintln!("processed {} reads", (before + n) / 500_000 * 500_000);
    }
    Ok(blocks)
}

// ---------------------------------------------------------------------------
// Reports
// ---------------------------------------------------------------------------

fn outcome_name(o: Outcome) -> &'static str {
    match o {
        Outcome::NoBarcode => "none",
        Outcome::Disallowed => "disallowed",
        Outcome::Dual => "dual",
        Outcome::Single => "single",
        Outcome::Fusion => "fusion",
        Outcome::TooShort => "too_short",
        Outcome::Written => "written",
    }
}

fn pct(part: u64, whole: u64) -> String {
    if whole == 0 {
        "-".to_string()
    } else {
        format!("{:.1}%", 100.0 * part as f64 / whole as f64)
    }
}

/// How the pool's thread time was spent, as (key, label, share)
fn pool_shares(t: &Timing) -> Vec<(&'static str, &'static str, Option<f64>)> {
    let total = t.total.as_secs_f64();
    let share = |d: Duration| (total > 0.0).then(|| (d.as_secs_f64() / total).clamp(0.0, 1.0));
    vec![
        ("read", "Reading and decompressing input", share(t.read)),
        ("search", "Searching, trimming, staging", share(t.search)),
        ("compress", "Compressing output", share(t.compress)),
        ("write", "Writing output", share(t.write)),
        ("idle", "Idle", share(t.idle)),
        ("input_starved", "  of which waiting for input", share(t.starved)),
    ]
}

fn pct_of(f: Option<f64>, digits: usize, missing: &str) -> String {
    f.map(|f| format!("{:.*}", digits, 100.0 * f)).unwrap_or_else(|| missing.to_string())
}

/// Thread time summary for the screen
fn pool_summary(t: &Timing, threads: usize) -> String {
    let mut text = format!("Thread time ({} threads, {:.1} thread-seconds):\n", threads, t.total.as_secs_f64());
    let shares = pool_shares(t);
    for (_, label, f) in &shares {
        let p = f.map(|f| format!("{:.1}%", 100.0 * f)).unwrap_or_else(|| "-".to_string());
        let _ = writeln!(text, "  {:<34}{:>10}", label, p);
    }
    let starved = shares.iter().find(|s| s.0 == "input_starved").and_then(|s| s.2).unwrap_or(0.0);
    if starved >= 0.10 {
        let _ = writeln!(
            text,
            "Input-bound: threads waited for input {:.0}% of the time. Each input file is read by one \
             thread at a time, so more (smaller) input files or faster storage would help",
            100.0 * starved
        );
    }
    text
}

/// Per-sample recovered reads and bases (dual + single end), as a share of all input
fn per_sample_table(t: &Local, set: &BarcodeSet) -> String {
    let s = &t.stats;
    let width = set.samples.iter().map(|x| x.name.len()).max().unwrap_or(6).max(6);
    let mut text = String::from(
        "Per sample (percentages are of all input reads / bases; N50 and median read quality are of \
         the reads written to the sample file):\n",
    );
    let _ = writeln!(
        text,
        "  {:<w$} {:>10} {:>7} {:>14} {:>7}  {:>9} {:>9}  {:>8} {:>6}",
        "Sample", "Reads", "%", "Bases", "%", "Dual", "Single", "N50", "MedQ",
        w = width
    );
    for (i, sample) in set.samples.iter().enumerate() {
        let (p, b) = (t.per_sample[i], t.per_sample_bases[i]);
        let (reads, bases) = (p[0] + p[1], b[0] + b[1]);
        let n50 = t.sample_reads[i].n50().map(|v| v.to_string()).unwrap_or_else(|| "-".to_string());
        let medq = t.sample_reads[i].median_quality().map(|q| format!("{:.1}", q)).unwrap_or_else(|| "-".to_string());
        let _ = writeln!(
            text,
            "  {:<w$} {:>10} {:>7} {:>14} {:>7}  {:>9} {:>9}  {:>8} {:>6}",
            sample.name, reads, pct(reads, s.total), bases, pct(bases, s.total_bases), p[0], p[1], n50, medq,
            w = width
        );
    }
    text
}

fn human_summary(t: &Local, set: &BarcodeSet, args: &Args, timing: &Timing, threads: usize, secs: f64) -> String {
    let s = &t.stats;
    let mut text = String::new();
    let line = |text: &mut String, label: &str, n: u64| {
        let _ = writeln!(text, "  {:<34}{:>10}  {:>7}", label, n, pct(n, s.total));
    };
    let _ = writeln!(text, "Reads processed: {}", s.total);
    if args.everything {
        line(&mut text, "Barcodes at both ends", s.both_ends);
        line(&mut text, "Barcode at one end only", s.one_end);
        line(&mut text, "No barcode found", s.no_barcode);
        let _ = writeln!(text, "  {:<34}{:>14}", "Bases processed (all reads)", s.total_bases);
    } else {
        line(&mut text, "Allowed, dual-end", s.dual);
        line(&mut text, &format!("Allowed, single-end{}", if args.single_end { "" } else { " (off: -s)" }), s.single);
        line(&mut text, "Disallowed barcode combinations", s.disallowed);
        if args.fusion {
            line(&mut text, "Fusions / chimeras", s.fusion);
        }
        line(&mut text, "No barcode found", s.no_barcode);
        line(&mut text, &format!("Too short (< {} after removal)", args.min_length), s.too_short);
        let _ = writeln!(text, "Recovered (allowed reads written to samples; fusions are not recovered):");
        let (rr, rb) = (s.dual + s.single, s.dual_bases + s.single_bases);
        let _ = writeln!(text, "  {:<34}{:>14}  {:>7}", "Recovered reads", rr, pct(rr, s.total));
        let _ = writeln!(text, "  {:<34}{:>14}  {:>7}", "Recovered bases", rb, pct(rb, s.total_bases));
        let _ = writeln!(text, "  {:<34}{:>14}", "Bases processed (all reads)", s.total_bases);
        text.push_str(&per_sample_table(t, set));
        if args.fusion {
            let allowed = s.dual + s.single + s.fusion + s.too_short;
            let _ = writeln!(text, "Fusion rate among reads with an allowed combination: {}", pct(s.fusion, allowed));
        }
        if !args.unassigned {
            let lost = s.disallowed + s.no_barcode + s.too_short;
            if lost > 0 {
                let _ = writeln!(text, "{} reads were not written anywhere (use -u to keep them)", lost);
            }
        }
    }
    text.push_str(&pool_summary(timing, threads));
    let _ = write!(
        text,
        "Done in {:.1} s ({:.0} reads/s). Output written to {}",
        secs,
        s.total as f64 / secs.max(1e-9),
        args.outdir.display()
    );
    text
}

fn stats_file_text(t: &Local, set: &BarcodeSet, args: &Args, timing: &Timing) -> String {
    let s = &t.stats;
    let mut text = String::from("#lpdemux statistics\n");
    let _ = writeln!(text, "reads_total\t{}", s.total);
    for (key, _, f) in pool_shares(timing) {
        let _ = writeln!(text, "thread_{}_percent\t{}", key, pct_of(f, 2, "NA"));
    }
    let mut row = |k: &str, v: u64| {
        let _ = writeln!(text, "{}\t{}", k, v);
    };
    if args.everything {
        row("barcodes_both_ends", s.both_ends);
        row("barcode_one_end", s.one_end);
        row("no_barcode", s.no_barcode);
    } else {
        row("allowed_dual_end", s.dual);
        row("allowed_single_end", s.single);
        row("disallowed_combinations", s.disallowed);
        row("fusions", s.fusion);
        row("no_barcode", s.no_barcode);
        row("too_short", s.too_short);
        let (rr, rb) = (s.dual + s.single, s.dual_bases + s.single_bases);
        row("bases_total", s.total_bases);
        row("reads_recovered", rr);
        row("bases_recovered", rb);
        row("fusion_bases", s.fusion_bases);
        let p2 = |part: u64, whole: u64| if whole == 0 { "NA".to_string() } else { format!("{:.2}", 100.0 * part as f64 / whole as f64) };
        let _ = writeln!(text, "reads_recovered_percent\t{}", p2(rr, s.total));
        let _ = writeln!(text, "bases_recovered_percent\t{}", p2(rb, s.total_bases));
        text.push_str("#sample\tdual_end\tsingle_end\tfusions\trecovered_reads\trecovered_reads_percent\trecovered_bases\trecovered_bases_percent\tfusion_bases\trecovered_n50\trecovered_median_quality\n");
        for (i, sample) in set.samples.iter().enumerate() {
            let (p, b) = (t.per_sample[i], t.per_sample_bases[i]);
            let (reads, bases) = (p[0] + p[1], b[0] + b[1]);
            let _ = writeln!(
                text,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                sample.name, p[0], p[1], p[2], reads, p2(reads, s.total), bases, p2(bases, s.total_bases), b[2],
                t.sample_reads[i].n50().map(|v| v.to_string()).unwrap_or_else(|| "NA".to_string()),
                t.sample_reads[i].median_quality().map(|q| format!("{:.2}", q)).unwrap_or_else(|| "NA".to_string())
            );
        }
    }
    text
}

fn counts_file_text(t: &Local, set: &BarcodeSet, gz: bool) -> String {
    let barcode = |h: &Option<Hit>| match h {
        Some(h) => set.seqs[h.seq as usize].label.clone(),
        None => "none".to_string(),
    };
    let orient = |h: &Option<Hit>| h.map(|h| h.kind.tag()).unwrap_or("-");
    let mut rows: Vec<(u64, String)> = t
        .counts
        .iter()
        .map(|((left, right, outcome, _), (reads, stem))| {
            let output = stem.as_deref().map(|s| output::file_name(s, gz)).unwrap_or_else(|| "-".to_string());
            let text = format!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                barcode(left), orient(left), barcode(right), orient(right), outcome_name(*outcome), output
            );
            (*reads, text)
        })
        .collect();
    rows.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    let mut text = String::from("#left_barcode\tleft_orientation\tright_barcode\tright_orientation\toutcome\toutput\treads\n");
    for (reads, row) in rows {
        let _ = writeln!(text, "{}\t{}", row, reads);
    }
    text
}

/// The --qc-file JSON: bin definitions, then passed reads (all, and per sample) and failed
/// reads (all, and per kind), each with read and base counts, N50, median read quality and
/// the length and quality histograms
fn qc_file_text(t: &Local, set: &BarcodeSet, args: &Args) -> String {
    let samples: Vec<String> = set
        .samples
        .iter()
        .zip(&t.sample_reads)
        .map(|(s, m)| qc::group_json(&s.name, &s.name, m))
        .collect();
    // fusions only exist with --fusion
    let kinds: Vec<usize> = (0..FAIL_KINDS.len()).filter(|&k| k != FAIL_FUSION || args.fusion).collect();
    let failed: Vec<String> = kinds.iter().map(|&k| qc::group_json(FAIL_KINDS[k].0, FAIL_KINDS[k].1, &t.failed_reads[k])).collect();
    let all_passed = ReadMetrics::combined(&t.sample_reads);
    let all_failed = ReadMetrics::combined(kinds.iter().map(|&k| &t.failed_reads[k]));
    format!(
        "{{\"format\":\"lpdemux-qc\",\"version\":1,\
         \"settings\":{{\"min_length\":{},\"single_end\":{},\"fusion\":{},\"retain_barcodes\":{},\"input_files\":{}}},\
         \"definitions\":{{\"passed\":{},\"failed\":{},\"quality\":{}}},\
         {},\
         \"passed\":{{\"all\":{},\"samples\":[{}]}},\
         \"failed\":{{\"all\":{},\"reasons\":[{}]}}}}\n",
        args.min_length,
        args.single_end,
        args.fusion,
        args.retain_barcodes,
        args.inputs.len(),
        qc::json_str("written to a sample file (dual- or single-end); length and quality as written, after barcode removal"),
        qc::json_str("not written to a sample file (disallowed combination, too short, no barcode, fusion); whole read"),
        qc::json_str("mean quality of the read's bases (Phred+33): the Phred score of their mean error probability"),
        qc::bins_json(),
        qc::group_json("all", "All passed reads", &all_passed),
        samples.join(","),
        qc::group_json("all", "All failed reads", &all_failed),
        failed.join(",")
    )
}

fn write_text(path: &PathBuf, text: &str) -> Result<(), String> {
    let file = File::create(path).map_err(|e| format!("cannot create {}: {}", path.display(), e))?;
    let mut w = BufWriter::new(file);
    w.write_all(text.as_bytes()).and_then(|_| w.flush()).map_err(|e| format!("cannot write {}: {}", path.display(), e))
}

// ---------------------------------------------------------------------------
// Main
// ---------------------------------------------------------------------------

fn two<T: Copy>(values: &[T], what: &str) -> Result<(T, T), String> {
    match values {
        [a] => Ok((*a, *a)),
        [a, b] => Ok((*a, *b)),
        _ => Err(format!("{} takes one value, or two comma-separated values (left,right)", what)),
    }
}

fn run(mut args: Args) -> Result<(), String> {
    let start = Instant::now();
    args.inputs = inputs::expand(&args.inputs)?;
    let (window_left, window_right) = two(&args.window, "--window")?;
    let (error_left, error_right) = two(&args.error_rate, "--error-rate")?;
    if window_left == 0 && window_right == 0 {
        return Err("--window: at least one window must be larger than 0".to_string());
    }
    for (rate, what) in [(error_left, "--error-rate"), (error_right, "--error-rate"), (args.fusion_error_rate, "--fusion-error-rate")] {
        if !(0.0..=0.5).contains(&rate) {
            return Err(format!("{} must be between 0 and 0.5", what));
        }
    }
    if args.everything && args.fusion {
        return Err("--fusion cannot be combined with --everything: --everything writes reads untrimmed \
                    and applies no acceptance rules".to_string());
    }
    if args.everything && args.qc_file.is_some() {
        return Err("--qc-file cannot be combined with --everything: with --everything no read is \
                    passed or failed".to_string());
    }
    if args.min_length == 0 {
        return Err("--min-length must be at least 1".to_string());
    }
    let threads = args.threads.unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    let gz = !args.uncompress;

    let set = barcodes::load(&args.barcodes)?;
    let cfg = Config {
        window_left,
        window_right,
        single_end: args.single_end,
        retain: args.retain_barcodes,
        fusion: args.fusion,
        everything: args.everything,
        min_length: args.min_length,
    };
    let proto = Searcher::new(&set, cfg, error_left, error_right, args.fusion_error_rate);
    eprintln!(
        "{} samples ({}), {} distinct barcodes, {} orientations searched per end; windows {},{}; error rate {},{}; \
         {} threads (adaptive); {} input file(s)",
        set.samples.len(),
        if set.dual_index { "i5 + i7" } else { "single barcode" },
        set.seqs.len(),
        proto.patterns_per_end(),
        window_left, window_right, error_left, error_right, threads, args.inputs.len()
    );

    fastq::check_readable(&args.inputs)?;
    fs::create_dir_all(&args.outdir).map_err(|e| format!("cannot create {}: {}", args.outdir.display(), e))?;

    let stems = Stems {
        sample: set.samples.iter().map(|s| s.stem.clone()).collect(),
        fusion: set.samples.iter().map(|s| format!("{}.fusion", s.stem)).collect(),
    };
    // output files known up front; --everything makes them as combinations are found
    let known_files = if args.everything {
        usize::MAX
    } else {
        set.samples.len() * if args.fusion { 2 } else { 1 } + usize::from(args.unassigned)
    };
    let stage_bytes = if known_files > MANY_FILES { STAGE_BYTES_MANY } else { STAGE_BYTES };
    let outputs = Outputs::new(args.outdir.clone(), gz, stage_bytes);
    let sched = Sched::new(args.inputs.len(), threads, WRITE_HIGH);
    let done = AtomicU64::new(0);
    let shared = Shared {
        set: &set,
        stems: &stems,
        opts: Opts { unassigned: args.unassigned || args.everything },
        done: &done,
        outputs: &outputs,
        inputs: &args.inputs,
        qc: args.qc_file.is_some(),
    };

    let mut totals = Local::new(set.samples.len());
    let mut timing = Timing::default();
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                let (sched, shared, searcher) = (&sched, &shared, proto.clone());
                scope.spawn(move || pool_thread(sched, shared, searcher))
            })
            .collect();
        for h in handles {
            // a panic has already stopped the other threads (PanicGuard) and is reported below
            if let Ok((local, t)) = h.join() {
                totals.merge(local);
                timing.add(&t);
            }
        }
    });
    if let Some(e) = sched.error() {
        return Err(e);
    }
    totals.sort_read_metrics();

    // two different barcode combinations must not share one output file name
    let mut owners: HashMap<&String, &ComboKey> = HashMap::new();
    for (key, stem) in &totals.combos {
        if let Some(other) = owners.insert(stem, key) {
            if other != key {
                return Err(format!(
                    "two different barcode combinations were both written to '{}'; rename samples so \
                     file names are unambiguous",
                    stem
                ));
            }
        }
    }
    totals.combos.clear();

    if let Some(path) = &args.counts_file {
        write_text(path, &counts_file_text(&totals, &set, gz))?;
    }
    if let Some(path) = &args.stats_file {
        write_text(path, &stats_file_text(&totals, &set, &args, &timing))?;
    }
    if let Some(path) = &args.qc_file {
        write_text(path, &qc_file_text(&totals, &set, &args))?;
    }
    eprintln!("{}", human_summary(&totals, &set, &args, &timing, threads, start.elapsed().as_secs_f64()));
    Ok(())
}

fn main() {
    let args = Args::parse();
    if let Err(message) = run(args) {
        eprintln!("error: {}", message);
        process::exit(1);
    }
}

