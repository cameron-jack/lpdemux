//! Writer threads. As in ReadChop, output is sharded by file name: every file belongs to
//! exactly one writer thread, which owns its file handles and does the compression, so
//! processing workers never wait on disk or on gzip.

use flate2::write::GzEncoder;
use flate2::Compression;
use std::collections::hash_map::DefaultHasher;
use std::collections::{HashMap, HashSet, VecDeque};
use std::fs::{File, OpenOptions};
use std::hash::{Hash, Hasher};
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::{Duration, Instant};

/// Files each writer keeps open at once (as ReadChop). The oldest is closed when another is
/// needed and re-opened in append mode later; concatenated gzip members are valid gzip.
const MAX_OPEN_FILES: usize = 50;

/// Buffer between the compressor and the disk, per open file
const FILE_BUFFER: usize = 256 << 10;

/// Gzip level. Compression is the heaviest part of writing, so this is a speed/size trade:
/// measured on FASTQ with the zlib-rs backend, level 1 is a "quick" mode that is fast but
/// gives files ~1.7x larger than classic gzip -1; level 3 is within 5% of level 6's size at
/// less than half its time.
const GZ_LEVEL: u32 = 3;

/// A block of already-formatted FASTQ for one output file
pub struct Chunk {
    pub stem: String,
    pub data: Vec<u8>,
}

pub fn file_name(stem: &str, gz: bool) -> String {
    format!("{}.{}", stem, if gz { "fastq.gz" } else { "fastq" })
}

/// Which writer thread owns this file
pub fn shard(stem: &str, writers: usize) -> usize {
    let mut hasher = DefaultHasher::new();
    stem.hash(&mut hasher);
    (hasher.finish() as usize) % writers.max(1)
}

enum Sink {
    Plain(BufWriter<File>),
    Gz(GzEncoder<BufWriter<File>>),
}

impl Sink {
    fn write_all(&mut self, data: &[u8]) -> io::Result<()> {
        match self {
            Sink::Plain(w) => w.write_all(data),
            Sink::Gz(w) => w.write_all(data),
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            Sink::Plain(mut w) => w.flush(),
            Sink::Gz(w) => w.finish()?.flush(),
        }
    }
}

/// Receive chunks until the channel closes, writing each to its file. On error the shared
/// `abort` flag is raised so the rest of the pipeline stops promptly. The time spent waiting
/// for chunks is added to `idle`, and the thread's lifetime to `total`, in nanoseconds.
pub fn run_writer(
    rx: flume::Receiver<Chunk>,
    dir: PathBuf,
    gz: bool,
    abort: &AtomicBool,
    idle: &AtomicU64,
    total: &AtomicU64,
) -> Result<(), String> {
    let start = Instant::now();
    let mut waited = Duration::ZERO;
    let result = write_loop(&rx, &dir, gz, abort, &mut waited);
    if result.is_err() {
        abort.store(true, Ordering::Relaxed);
    }
    let ns = |d: Duration| u64::try_from(d.as_nanos()).unwrap_or(u64::MAX);
    idle.fetch_add(ns(waited), Ordering::Relaxed);
    total.fetch_add(ns(start.elapsed()), Ordering::Relaxed);
    result
}

fn write_loop(
    rx: &flume::Receiver<Chunk>,
    dir: &PathBuf,
    gz: bool,
    abort: &AtomicBool,
    waited: &mut Duration,
) -> Result<(), String> {
    let mut open: HashMap<String, Sink> = HashMap::new();
    let mut order: VecDeque<String> = VecDeque::new(); // open files, oldest first
    let mut created: HashSet<String> = HashSet::new();
    let err = |what: &str, stem: &str, e: io::Error| format!("{} {}: {}", what, file_name(stem, gz), e);

    loop {
        let t = Instant::now();
        let next = rx.recv();
        *waited += t.elapsed();
        let Ok(chunk) = next else { break }; // every worker has finished

        if abort.load(Ordering::Relaxed) {
            break;
        }
        if !open.contains_key(&chunk.stem) {
            if open.len() >= MAX_OPEN_FILES {
                if let Some(oldest) = order.pop_front() {
                    if let Some(sink) = open.remove(&oldest) {
                        sink.finish().map_err(|e| err("cannot finish", &oldest, e))?;
                    }
                }
            }
            let path = dir.join(file_name(&chunk.stem, gz));
            let file = if created.contains(&chunk.stem) {
                OpenOptions::new().append(true).open(&path)
            } else {
                File::create(&path) // first time this run: start the file afresh
            }
            .map_err(|e| err("cannot open", &chunk.stem, e))?;
            created.insert(chunk.stem.clone());
            let buffered = BufWriter::with_capacity(FILE_BUFFER, file);
            open.insert(
                chunk.stem.clone(),
                if gz {
                    Sink::Gz(GzEncoder::new(buffered, Compression::new(GZ_LEVEL)))
                } else {
                    Sink::Plain(buffered)
                },
            );
            order.push_back(chunk.stem.clone());
        }
        open.get_mut(&chunk.stem)
            .expect("sink was just opened")
            .write_all(&chunk.data)
            .map_err(|e| err("cannot write", &chunk.stem, e))?;
    }

    for (stem, sink) in open {
        sink.finish().map_err(|e| err("cannot finish", &stem, e))?;
    }
    Ok(())
}
