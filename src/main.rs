//! lpdemux - demultiplex LongPlex reads by the barcodes at the two ends of each read.
//!
//! Threading follows ReadChop:
//!
//!   reader threads ──► processing workers ──► writer threads
//!   (read + gunzip)    (search, trim, count)   (sharded by file name, gzip, disk)
//!
//! The size of each pool is set separately with `--readers`, `--workers` and `--writers`
//! (each at least 1, default 1), and the values are used exactly as given.
//!
//! Readers draw from a shared pool of input files, and each reader fills its own read
//! buffer (a bounded queue); every worker pulls batches from whichever reader buffer has
//! one ready. A reader that finds no file left simply exits.
//!
//! Every stage is connected by a bounded queue, so a slow disk fills the queues and slows
//! the readers rather than stalling the workers on each write, and fast stages are never
//! starved. Reads travel in batches of a few thousand, each worker formats its output
//! per file and keeps its own statistics, and the writers do all compression.
//! Reads are processed in parallel, so the order of reads within an output file is not
//! guaranteed to match the input order.
//!
//! To show bottlenecks, each stage records how long its threads spend waiting on the
//! queues: readers blocked on a full read buffer, workers waiting for input or blocked on a
//! full writer queue, and writers idle waiting for output. The busiest stage, the one that
//! waits least, is the likely bottleneck and is reported at the end.

mod barcodes;
mod fastq;
mod inputs;
mod output;
mod search;

use barcodes::BarcodeSet;
use clap::Parser;
use fastq::{FastqFile, Record};
use flume::{Receiver, Sender};
use output::Chunk;
use search::{Config, Decision, Hit, Outcome, Searcher};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::process;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::time::{Duration, Instant};

/// A batch ends at this many reads or this many bytes, whichever comes first
const BATCH_READS: usize = 4_000;
const BATCH_BYTES: usize = 4 << 20;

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
Threads: --readers read and decompress input files, --workers search reads, --writers\n\
compress and write output files. Each defaults to 1; set them to suit your machine.\n\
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

    /// Reader threads: read and decompress input files (at least 1)
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..))]
    readers: usize,

    /// Worker threads: search, classify and trim reads (at least 1)
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..))]
    workers: usize,

    /// Writer threads: compress and write output files (at least 1)
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..))]
    writers: usize,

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

type ReadMsg = Result<Vec<Record>, String>;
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
    abort: &'a AtomicBool,
    done: &'a AtomicU64,
    waits: &'a Waits,
}

/// Time spent by each stage, in nanoseconds summed over its threads. Each thread adds its
/// own totals once, when it finishes, so the counters are not contended while running.
#[derive(Default)]
struct Waits {
    /// lifetime of all reader threads
    reader_total: AtomicU64,
    /// readers blocked sending to a full read buffer (the stages after them are slower)
    reader_blocked: AtomicU64,
    /// lifetime of all worker threads
    worker_total: AtomicU64,
    /// workers waiting for a batch with every read buffer empty (readers are slower)
    worker_starved: AtomicU64,
    /// workers blocked sending to a full writer queue (writers are slower)
    worker_blocked: AtomicU64,
    /// lifetime of all writer threads
    writer_total: AtomicU64,
    /// writers waiting for output with an empty queue (more writers than needed)
    writer_idle: AtomicU64,
}

fn nanos(d: Duration) -> u64 {
    u64::try_from(d.as_nanos()).unwrap_or(u64::MAX)
}

fn add_time(counter: &AtomicU64, d: Duration) {
    counter.fetch_add(nanos(d), Ordering::Relaxed);
}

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

/// What one worker counted; merged at the end so no counter is shared while running
struct Local {
    stats: Stats,
    /// per sample: dual, single, fusion
    per_sample: Vec<[u64; 3]>,
    /// the same split, in bases written
    per_sample_bases: Vec<[u64; 3]>,
    /// reads, and the output stem they went to
    counts: HashMap<CountKey, (u64, Option<String>)>,
    combos: HashMap<ComboKey, String>,
}

impl Local {
    fn new(samples: usize) -> Self {
        Self { stats: Stats::default(), per_sample: vec![[0; 3]; samples], per_sample_bases: vec![[0; 3]; samples], counts: HashMap::new(), combos: HashMap::new() }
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
        for (key, (reads, stem)) in o.counts {
            self.counts.entry(key).or_insert((0, stem)).0 += reads;
        }
        self.combos.extend(o.combos);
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

/// Reader thread: runs `read_files` and records how long it was blocked on a full buffer
fn reader(files: &[PathBuf], next: &AtomicUsize, tx: Sender<ReadMsg>, abort: &AtomicBool, waits: &Waits) {
    let start = Instant::now();
    let mut blocked = Duration::ZERO;
    read_files(files, next, tx, abort, &mut blocked);
    add_time(&waits.reader_blocked, blocked);
    add_time(&waits.reader_total, start.elapsed());
}

/// Takes the next unread input file, then feeds its batches into the queue
fn read_files(files: &[PathBuf], next: &AtomicUsize, tx: Sender<ReadMsg>, abort: &AtomicBool, blocked: &mut Duration) {
    loop {
        if abort.load(Ordering::Relaxed) {
            return;
        }
        let i = next.fetch_add(1, Ordering::Relaxed);
        let Some(path) = files.get(i) else { return };
        let mut file = match FastqFile::open(path) {
            Ok(f) => f,
            Err(e) => {
                // The worker that receives this sets `abort`; setting it here first would make
                // the workers stop before they ever read the message.
                let _ = tx.send(Err(e));
                return;
            }
        };
        loop {
            if abort.load(Ordering::Relaxed) {
                return;
            }
            match file.next_batch(BATCH_READS, BATCH_BYTES) {
                Ok(batch) if batch.is_empty() => break,
                Ok(batch) => {
                    let t = Instant::now();
                    let sent = tx.send(Ok(batch));
                    *blocked += t.elapsed();
                    if sent.is_err() {
                        return; // no workers left
                    }
                }
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
            }
        }
    }
}

/// The next batch from any reader's buffer. Buffers are tried in turn (starting after the
/// last one used, so no reader is favoured), and if all are empty this waits on all of them
/// at once. A buffer whose reader has finished and which is empty is dropped; `None` means
/// every reader is done.
fn next_batch(rxs: &mut Vec<Receiver<ReadMsg>>, start: &mut usize) -> Option<ReadMsg> {
    loop {
        let n = rxs.len();
        let mut finished = false;
        for k in 0..n {
            let i = (*start + k) % n;
            match rxs[i].try_recv() {
                Ok(msg) => {
                    *start = i + 1;
                    return Some(msg);
                }
                Err(flume::TryRecvError::Disconnected) => finished = true,
                Err(flume::TryRecvError::Empty) => {}
            }
        }
        if finished {
            rxs.retain(|r| !(r.is_disconnected() && r.is_empty()));
        }
        if rxs.is_empty() {
            return None;
        }
        let mut sel = flume::Selector::new();
        for r in rxs.iter() {
            sel = sel.recv(r, |res| res);
        }
        // The timeout is a safety net: flume's selector can miss the wake-up when the last
        // reader closes its buffer, which would leave the worker parked forever. Messages
        // themselves wake it immediately; the timeout only bounds the shutdown case.
        match sel.wait_timeout(Duration::from_millis(20)) {
            Ok(Ok(msg)) => return Some(msg),
            _ => {} // a buffer closed, or the wait timed out: loop to re-check every buffer
        }
    }
}

/// Worker thread: runs `work` and records how long it waited for input and on the writers
fn worker(rxs: Vec<Receiver<ReadMsg>>, writers: Vec<Sender<Chunk>>, searcher: Searcher, sh: &Shared) -> Result<Local, String> {
    let start = Instant::now();
    let (mut starved, mut blocked) = (Duration::ZERO, Duration::ZERO);
    let result = work(rxs, writers, searcher, sh, &mut starved, &mut blocked);
    add_time(&sh.waits.worker_starved, starved);
    add_time(&sh.waits.worker_blocked, blocked);
    add_time(&sh.waits.worker_total, start.elapsed());
    result
}

/// Search, classify and trim each read, count it, and hand the formatted output for each
/// file to the writer that owns it.
fn work(
    mut rxs: Vec<Receiver<ReadMsg>>,
    writers: Vec<Sender<Chunk>>,
    mut searcher: Searcher,
    sh: &Shared,
    starved: &mut Duration,
    blocked: &mut Duration,
) -> Result<Local, String> {
    let mut local = Local::new(sh.set.samples.len());
    let mut buf = Vec::new();
    let mut out: HashMap<Target, Vec<u8>> = HashMap::new();

    let mut start = 0usize;
    loop {
        let t = Instant::now();
        let msg = next_batch(&mut rxs, &mut start);
        *starved += t.elapsed();
        let Some(msg) = msg else { break };
        let records = match msg {
            Ok(r) => r,
            Err(e) => {
                sh.abort.store(true, Ordering::Relaxed);
                return Err(e);
            }
        };
        if sh.abort.load(Ordering::Relaxed) {
            break;
        }

        for rec in &records {
            let d = searcher.classify(sh.set, rec.seq(), &mut buf);
            let target = target_of(&d, sh.opts);

            if let Some((t, trimmed)) = target {
                let keep = if trimmed { d.keep } else { (0, rec.len()) };
                rec.append(keep, out.entry(t).or_default());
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
                }
                Outcome::Single => {
                    let i = d.sample.expect("allowed reads have a sample");
                    s.single += 1;
                    s.single_bases += kept;
                    local.per_sample[i][1] += 1;
                    local.per_sample_bases[i][1] += kept;
                }
                Outcome::Fusion => {
                    let i = d.sample.expect("fusion reads have a sample");
                    let all = rec.len() as u64; // written untouched
                    s.fusion += 1;
                    s.fusion_bases += all;
                    local.per_sample[i][2] += 1;
                    local.per_sample_bases[i][2] += all;
                }
                Outcome::Disallowed => s.disallowed += 1,
                Outcome::NoBarcode => s.no_barcode += 1,
                Outcome::TooShort => s.too_short += 1,
                Outcome::Written => {
                    if d.left.is_some() && d.right.is_some() {
                        s.both_ends += 1;
                    } else {
                        s.one_end += 1;
                    }
                }
            }
        }

        // one block per file; each goes to the writer thread that owns that file
        for (t, data) in out.drain() {
            let stem = stem_of(t, sh.stems, &mut local.combos, sh.set);
            let writer = &writers[output::shard(&stem, writers.len())];
            let t = Instant::now();
            let sent = writer.send(Chunk { stem, data });
            *blocked += t.elapsed();
            if sent.is_err() {
                // A writer only stops early when the run is already aborting; the real cause
                // is reported by whoever raised `abort`, so this is a silent stop (empty message).
                let already = sh.abort.swap(true, Ordering::Relaxed);
                return Err(if already { String::new() } else { "a writer thread stopped unexpectedly".to_string() });
            }
        }

        let n = records.len() as u64;
        let before = sh.done.fetch_add(n, Ordering::Relaxed);
        if before / 500_000 != (before + n) / 500_000 {
            eprintln!("processed {} reads", (before + n) / 500_000 * 500_000);
        }
    }
    Ok(local)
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

/// `part` as a fraction of `total`; `None` if the stage recorded no time
fn frac(part: &AtomicU64, total: &AtomicU64) -> Option<f64> {
    let t = total.load(Ordering::Relaxed);
    (t > 0).then(|| (part.load(Ordering::Relaxed) as f64 / t as f64).clamp(0.0, 1.0))
}

/// Waiting time of each stage as a fraction of its thread time
struct WaitShares {
    reader_blocked: Option<f64>,
    worker_starved: Option<f64>,
    worker_blocked: Option<f64>,
    writer_idle: Option<f64>,
}

impl WaitShares {
    fn of(w: &Waits) -> Self {
        Self {
            reader_blocked: frac(&w.reader_blocked, &w.reader_total),
            worker_starved: frac(&w.worker_starved, &w.worker_total),
            worker_blocked: frac(&w.worker_blocked, &w.worker_total),
            writer_idle: frac(&w.writer_idle, &w.writer_total),
        }
    }

    /// The busiest stage (the one that waited least): (name, busy fraction, advice)
    fn bottleneck(&self) -> Option<(&'static str, f64, &'static str)> {
        let worker_wait = self.worker_starved.zip(self.worker_blocked).map(|(a, b)| a + b);
        [
            ("readers", self.reader_blocked, "try more --readers (only helps with several input files)"),
            ("workers", worker_wait, "try more --workers"),
            ("writers", self.writer_idle, "try more --writers, or --uncompress"),
        ]
        .into_iter()
        .filter_map(|(name, wait, advice)| wait.map(|w| (name, (1.0 - w).clamp(0.0, 1.0), advice)))
        .max_by(|a, b| a.1.total_cmp(&b.1))
    }
}

fn pct_of(f: Option<f64>, digits: usize, missing: &str) -> String {
    f.map(|f| format!("{:.*}", digits, 100.0 * f)).unwrap_or_else(|| missing.to_string())
}

/// Thread waiting summary for the screen
fn wait_summary(w: &Waits) -> String {
    let s = WaitShares::of(w);
    let p = |f: Option<f64>| pct_of(f, 1, "-") + if f.is_some() { "%" } else { "" };
    let mut text = String::from("Thread waiting (share of each stage's thread time):\n");
    for (label, f) in [
        ("Readers blocked, input buffers full", s.reader_blocked),
        ("Workers waiting for input", s.worker_starved),
        ("Workers blocked, writer queues full", s.worker_blocked),
        ("Writers idle, waiting for output", s.writer_idle),
    ] {
        let _ = writeln!(text, "  {:<34}{:>10}", label, p(f));
    }
    if let Some((name, busy, advice)) = s.bottleneck() {
        let _ = writeln!(text, "Busiest stage: {} ({:.1}% busy), the likely bottleneck; {}", name, 100.0 * busy, advice);
    }
    text
}

/// Per-sample recovered reads and bases (dual + single end), as a share of all input
fn per_sample_table(t: &Local, set: &BarcodeSet) -> String {
    let s = &t.stats;
    let width = set.samples.iter().map(|x| x.name.len()).max().unwrap_or(6).max(6);
    let mut text = String::from("Per sample (percentages are of all input reads / bases):\n");
    let _ = writeln!(
        text,
        "  {:<w$} {:>10} {:>7} {:>14} {:>7}  {:>9} {:>9}",
        "Sample", "Reads", "%", "Bases", "%", "Dual", "Single",
        w = width
    );
    for (i, sample) in set.samples.iter().enumerate() {
        let (p, b) = (t.per_sample[i], t.per_sample_bases[i]);
        let (reads, bases) = (p[0] + p[1], b[0] + b[1]);
        let _ = writeln!(
            text,
            "  {:<w$} {:>10} {:>7} {:>14} {:>7}  {:>9} {:>9}",
            sample.name, reads, pct(reads, s.total), bases, pct(bases, s.total_bases), p[0], p[1],
            w = width
        );
    }
    text
}

fn human_summary(t: &Local, set: &BarcodeSet, args: &Args, waits: &Waits, secs: f64) -> String {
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
    text.push_str(&wait_summary(waits));
    let _ = write!(
        text,
        "Done in {:.1} s ({:.0} reads/s). Output written to {}",
        secs,
        s.total as f64 / secs.max(1e-9),
        args.outdir.display()
    );
    text
}

fn stats_file_text(t: &Local, set: &BarcodeSet, args: &Args, waits: &Waits) -> String {
    let s = &t.stats;
    let mut text = String::from("#lpdemux statistics\n");
    let _ = writeln!(text, "reads_total\t{}", s.total);
    let w = WaitShares::of(waits);
    for (key, f) in [
        ("reader_blocked_percent", w.reader_blocked),
        ("worker_starved_percent", w.worker_starved),
        ("worker_blocked_percent", w.worker_blocked),
        ("writer_idle_percent", w.writer_idle),
    ] {
        let _ = writeln!(text, "{}\t{}", key, pct_of(f, 2, "NA"));
    }
    let _ = writeln!(text, "busiest_stage\t{}", w.bottleneck().map(|b| b.0).unwrap_or("NA"));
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
        text.push_str("#sample\tdual_end\tsingle_end\tfusions\trecovered_reads\trecovered_reads_percent\trecovered_bases\trecovered_bases_percent\tfusion_bases\n");
        for (i, sample) in set.samples.iter().enumerate() {
            let (p, b) = (t.per_sample[i], t.per_sample_bases[i]);
            let (reads, bases) = (p[0] + p[1], b[0] + b[1]);
            let _ = writeln!(
                text,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                sample.name, p[0], p[1], p[2], reads, p2(reads, s.total), bases, p2(bases, s.total_bases), b[2]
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
    if args.min_length == 0 {
        return Err("--min-length must be at least 1".to_string());
    }
    // used exactly as given; clap has already rejected values below 1
    let (readers, workers, writers) = (args.readers, args.workers, args.writers);
    let queue = workers * 2 + 2;
    // each reader has its own buffer; together they hold about one queue's worth of batches
    let buffer = queue.div_ceil(readers).max(2);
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
         {} search + {} writer threads, {} reader(s); {} input file(s)",
        set.samples.len(),
        if set.dual_index { "i5 + i7" } else { "single barcode" },
        set.seqs.len(),
        proto.patterns_per_end(),
        window_left, window_right, error_left, error_right, workers, writers, readers, args.inputs.len()
    );

    fastq::check_readable(&args.inputs)?;
    fs::create_dir_all(&args.outdir).map_err(|e| format!("cannot create {}: {}", args.outdir.display(), e))?;

    let stems = Stems {
        sample: set.samples.iter().map(|s| s.stem.clone()).collect(),
        fusion: set.samples.iter().map(|s| format!("{}.fusion", s.stem)).collect(),
    };
    let abort = AtomicBool::new(false);
    let done = AtomicU64::new(0);
    let next_file = AtomicUsize::new(0);
    let waits = Waits::default();
    let shared = Shared {
        set: &set,
        stems: &stems,
        opts: Opts { unassigned: args.unassigned || args.everything },
        abort: &abort,
        done: &done,
        waits: &waits,
    };

    let (mut totals, error) = std::thread::scope(|scope| {
        let mut read_tx = Vec::new();
        let mut read_rx = Vec::new();
        for _ in 0..readers {
            let (tx, rx) = flume::bounded::<ReadMsg>(buffer);
            read_tx.push(tx);
            read_rx.push(rx);
        }

        let mut writer_tx = Vec::new();
        let mut writer_handles = Vec::new();
        for _ in 0..writers {
            let (tx, rx) = flume::bounded::<Chunk>(queue);
            writer_tx.push(tx);
            let dir = args.outdir.clone();
            let (abort, waits) = (&abort, &waits);
            writer_handles.push(scope.spawn(move || {
                output::run_writer(rx, dir, gz, abort, &waits.writer_idle, &waits.writer_total)
            }));
        }

        let mut worker_handles = Vec::new();
        for _ in 0..workers {
            let (rx, wtx, searcher, shared) = (read_rx.clone(), writer_tx.clone(), proto.clone(), &shared);
            worker_handles.push(scope.spawn(move || worker(rx, wtx, searcher, shared)));
        }
        // only the threads hold queue ends now, so each queue closes when its producers finish
        drop(read_rx);
        drop(writer_tx);

        let mut reader_handles = Vec::new();
        for tx in read_tx {
            let (files, next, abort, waits) = (&args.inputs, &next_file, &abort, &waits);
            reader_handles.push(scope.spawn(move || reader(files, next, tx, abort, waits)));
        }

        for h in reader_handles {
            h.join().expect("reader thread panicked");
        }
        let mut error: Option<String> = None;
        let mut totals = Local::new(set.samples.len());
        for h in worker_handles {
            match h.join().expect("worker thread panicked") {
                Ok(local) => totals.merge(local),
                Err(e) if e.is_empty() => {}
                Err(e) => error = error.or(Some(e)),
            }
        }
        // a writer's own message is more informative than a worker noticing it stopped
        let mut writer_error: Option<String> = None;
        for h in writer_handles {
            if let Err(e) = h.join().expect("writer thread panicked") {
                writer_error = writer_error.or(Some(e));
            }
        }
        let error = writer_error.or(error);
        // all silent stops but no cause recorded: cannot happen, but never report success
        (totals, error)
    });
    if let Some(e) = error {
        return Err(e);
    }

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
        write_text(path, &stats_file_text(&totals, &set, &args, &waits))?;
    }
    eprintln!("{}", human_summary(&totals, &set, &args, &waits, start.elapsed().as_secs_f64()));
    Ok(())
}

fn main() {
    let args = Args::parse();
    if let Err(message) = run(args) {
        eprintln!("error: {}", message);
        process::exit(1);
    }
}
