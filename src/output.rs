//! Output files. Any pool thread can stage, compress or write any file:
//!
//! * Formatted reads for a file are added to its staging buffer. Once that holds
//!   `stage_bytes`, the thread that filled it takes the contents and compresses them as one
//!   complete gzip member, outside any lock, so many threads can compress the same file at once.
//! * Compressed blocks are appended to the file by one thread at a time (the scheduler
//!   ensures this). Concatenated gzip members are valid gzip, so a file is simply a run of
//!   blocks.
//!
//! Files are numbered in the order they are first used; the number is what the scheduler
//! tracks.

use flate2::write::GzEncoder;
use flate2::Compression;
use std::collections::{HashMap, VecDeque};
use std::fs::{File, OpenOptions};
use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, MutexGuard};

/// Files kept open at once (as ReadChop). The least recently written is closed when another
/// is needed and re-opened in append mode later.
const MAX_OPEN_FILES: usize = 50;

/// Gzip level. Compression is the heaviest part of writing, so this is a speed/size trade:
/// measured on FASTQ with the zlib-rs backend, level 1 is a "quick" mode that is fast but
/// gives files ~1.7x larger than classic gzip -1; level 3 is within 5% of level 6's size at
/// less than half its time.
const GZ_LEVEL: u32 = 3;

pub fn file_name(stem: &str, gz: bool) -> String {
    format!("{}.{}", stem, if gz { "fastq.gz" } else { "fastq" })
}

/// Lock a mutex, ignoring poisoning: a thread that panicked has already stopped the run,
/// and the data is only used to finish or report it
fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

/// One output file
pub struct Slot {
    pub id: usize,
    pub stem: String,
    /// formatted reads not yet compressed
    stage: Mutex<Vec<u8>>,
    /// whether the file has been created this run (later opens append)
    created: AtomicBool,
}

#[derive(Default)]
struct Registry {
    by_stem: HashMap<String, Arc<Slot>>,
    all: Vec<Arc<Slot>>,
}

#[derive(Default)]
struct OpenFiles {
    handles: HashMap<usize, File>,
    /// open files, least recently written first
    order: VecDeque<usize>,
}

pub struct Outputs {
    dir: PathBuf,
    gz: bool,
    stage_bytes: usize,
    registry: Mutex<Registry>,
    open: Mutex<OpenFiles>,
}

impl Outputs {
    pub fn new(dir: PathBuf, gz: bool, stage_bytes: usize) -> Self {
        Self { dir, gz, stage_bytes, registry: Mutex::default(), open: Mutex::default() }
    }

    /// Number of output files used so far
    pub fn len(&self) -> usize {
        lock(&self.registry).all.len()
    }

    /// The file for this stem, registering it on first use
    pub fn slot(&self, stem: &str) -> Arc<Slot> {
        let mut reg = lock(&self.registry);
        if let Some(s) = reg.by_stem.get(stem) {
            return s.clone();
        }
        let slot = Arc::new(Slot {
            id: reg.all.len(),
            stem: stem.to_string(),
            stage: Mutex::new(Vec::new()),
            created: AtomicBool::new(false),
        });
        reg.all.push(slot.clone());
        reg.by_stem.insert(stem.to_string(), slot.clone());
        slot
    }

    pub fn slot_by_id(&self, id: usize) -> Arc<Slot> {
        lock(&self.registry).all[id].clone()
    }

    /// Add formatted reads to a file's staging buffer. If the buffer is now full, its
    /// contents are taken and returned for compression.
    pub fn stage(&self, slot: &Slot, mut data: Vec<u8>) -> Option<Vec<u8>> {
        let mut stage = lock(&slot.stage);
        if stage.is_empty() {
            std::mem::swap(&mut *stage, &mut data); // no copy
        } else {
            stage.extend_from_slice(&data);
        }
        (stage.len() >= self.stage_bytes).then(|| std::mem::take(&mut *stage))
    }

    /// Whatever is left in a file's staging buffer (used once all reads are processed)
    pub fn take_stage(&self, slot: &Slot) -> Vec<u8> {
        std::mem::take(&mut *lock(&slot.stage))
    }

    /// Compress a block as one complete gzip member (or pass it through with --uncompress)
    pub fn compress(&self, slot: &Slot, raw: Vec<u8>) -> Result<Vec<u8>, String> {
        if !self.gz {
            return Ok(raw);
        }
        let mut enc = GzEncoder::new(Vec::with_capacity(raw.len() / 3 + 64), Compression::new(GZ_LEVEL));
        enc.write_all(&raw)
            .and_then(|_| enc.finish())
            .map_err(|e| format!("cannot compress {}: {}", file_name(&slot.stem, self.gz), e))
    }

    /// Append blocks to a file. The caller must be the only thread writing this file.
    pub fn write(&self, slot: &Slot, blocks: &[Vec<u8>]) -> Result<(), String> {
        let name = file_name(&slot.stem, self.gz);
        let held = {
            let mut open = lock(&self.open);
            let h = open.handles.remove(&slot.id);
            if h.is_some() {
                open.order.retain(|&i| i != slot.id);
            }
            h
        };
        let mut file = match held {
            Some(f) => f,
            None => {
                let path = self.dir.join(&name);
                if slot.created.swap(true, Ordering::Relaxed) {
                    OpenOptions::new().append(true).open(&path)
                } else {
                    File::create(&path) // first time this run: start the file afresh
                }
                .map_err(|e| format!("cannot open {}: {}", name, e))?
            }
        };
        for block in blocks {
            file.write_all(block).map_err(|e| format!("cannot write {}: {}", name, e))?;
        }
        let mut open = lock(&self.open);
        open.handles.insert(slot.id, file);
        open.order.push_back(slot.id);
        while open.handles.len() > MAX_OPEN_FILES {
            match open.order.pop_front() {
                Some(oldest) => drop(open.handles.remove(&oldest)), // closes it
                None => break,
            }
        }
        Ok(())
    }
}
