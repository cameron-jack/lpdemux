//! The adaptive thread pool's scheduler. Every pool thread repeatedly asks for a task and
//! runs it; a task never waits on another thread, so any thread can do any kind of work:
//!
//! * **Read**: decompress the next batch of one input file (one thread per file at a time)
//! * **Process**: search, trim and format one batch, compressing any full staging buffers
//! * **Flush**: compress what is left in one file's staging buffer, once all input is processed
//! * **Write**: append one file's compressed blocks to disk (one thread per file at a time)
//!
//! Threads go where work is piling up. Writing comes first when a lot of compressed data is
//! waiting (or the input is finished); otherwise processing when enough batches are ready,
//! otherwise reading while the batch queue is short. If searching is slow, batches pile up,
//! reading stops and every thread processes; if the disk is slow, threads move to writing.
//! The same limits bound the memory used.

use crate::fastq::{Batch, FastqFile};
use std::collections::VecDeque;
use std::sync::{Condvar, Mutex, MutexGuard};
use std::time::{Duration, Instant};

pub enum Task {
    /// `file` is `None` if the input has not been opened yet
    Read { input: usize, file: Option<FastqFile>, batch: Batch },
    Process(Batch),
    Flush(usize),
    Write { file: usize, blocks: Vec<Vec<u8>> },
    Exit,
}

enum Input {
    Unopened,
    Idle(FastqFile),
    Busy,
    Done,
}

#[derive(Default)]
struct Pending {
    blocks: Vec<Vec<u8>>,
    writing: bool,
    queued: bool,
}

struct State {
    inputs: Vec<Input>,
    /// inputs not yet finished
    inputs_left: usize,
    ready: VecDeque<Batch>,
    free: Vec<Batch>,
    processing: usize,
    /// compressed blocks waiting for each output file
    pending: Vec<Pending>,
    /// files with blocks waiting and no thread writing them
    write_queue: VecDeque<usize>,
    writing: usize,
    /// compressed bytes waiting or being written
    pending_bytes: usize,
    flush_started: bool,
    flush_queue: VecDeque<usize>,
    flushing: usize,
    error: Option<String>,
    aborted: bool,
}

impl State {
    /// All input read and processed
    fn input_done(&self) -> bool {
        self.inputs_left == 0 && self.ready.is_empty() && self.processing == 0
    }

    fn finished(&self) -> bool {
        self.input_done()
            && self.flush_started
            && self.flush_queue.is_empty()
            && self.flushing == 0
            && self.write_queue.is_empty()
            && self.writing == 0
    }

    fn readable(&self) -> Option<usize> {
        // prefer files already open, so few are open at once
        let open = self.inputs.iter().position(|i| matches!(i, Input::Idle(_)));
        open.or_else(|| self.inputs.iter().position(|i| matches!(i, Input::Unopened)))
    }

    fn push_block(&mut self, file: usize, block: Vec<u8>) {
        if block.is_empty() {
            return;
        }
        if self.pending.len() <= file {
            self.pending.resize_with(file + 1, Pending::default);
        }
        self.pending_bytes += block.len();
        let p = &mut self.pending[file];
        p.blocks.push(block);
        if !p.writing && !p.queued {
            p.queued = true;
            self.write_queue.push_back(file);
        }
    }

    fn take_write(&mut self) -> Option<Task> {
        let file = self.write_queue.pop_front()?;
        let p = &mut self.pending[file];
        p.queued = false;
        p.writing = true;
        self.writing += 1;
        Some(Task::Write { file, blocks: std::mem::take(&mut p.blocks) })
    }
}

/// Time one pool thread spent on each kind of work
#[derive(Default, Clone, Copy)]
pub struct Timing {
    pub total: Duration,
    pub read: Duration,
    pub search: Duration,
    pub compress: Duration,
    pub write: Duration,
    /// waiting for any task to become available
    pub idle: Duration,
    /// the part of `idle` when no batch was ready and every unfinished input was being read
    pub starved: Duration,
}

impl Timing {
    pub fn add(&mut self, o: &Timing) {
        self.total += o.total;
        self.read += o.read;
        self.search += o.search;
        self.compress += o.compress;
        self.write += o.write;
        self.idle += o.idle;
        self.starved += o.starved;
    }
}

pub struct Sched {
    state: Mutex<State>,
    cv: Condvar,
    /// stop reading when this many batches are ready
    high: usize,
    /// process (rather than read) once this many batches are ready
    low: usize,
    /// write first when this many compressed bytes are waiting; at twice this, only write
    write_high: usize,
}

impl Sched {
    pub fn new(inputs: usize, threads: usize, write_high: usize) -> Self {
        let state = State {
            inputs: (0..inputs).map(|_| Input::Unopened).collect(),
            inputs_left: inputs,
            ready: VecDeque::new(),
            free: Vec::new(),
            processing: 0,
            pending: Vec::new(),
            write_queue: VecDeque::new(),
            writing: 0,
            pending_bytes: 0,
            flush_started: false,
            flush_queue: VecDeque::new(),
            flushing: 0,
            error: None,
            aborted: false,
        };
        Self { state: Mutex::new(state), cv: Condvar::new(), high: 2 * threads + 2, low: (threads / 2).max(1), write_high }
    }

    fn lock(&self) -> MutexGuard<'_, State> {
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn choose(&self, s: &mut State, outputs: &dyn Fn() -> usize) -> Option<Task> {
        let input_done = s.input_done();
        if s.pending_bytes >= self.write_high || input_done {
            if let Some(t) = s.take_write() {
                return Some(t);
            }
        }
        // far too much waiting for disk: make nothing more until writes catch up
        let full = s.pending_bytes >= 2 * self.write_high;
        let readable = if !full && s.ready.len() < self.high { s.readable() } else { None };
        if !full && !s.ready.is_empty() && (s.ready.len() >= self.low || readable.is_none()) {
            s.processing += 1;
            return s.ready.pop_front().map(Task::Process);
        }
        if let Some(input) = readable {
            let file = match std::mem::replace(&mut s.inputs[input], Input::Busy) {
                Input::Idle(f) => Some(f),
                _ => None,
            };
            let batch = s.free.pop().unwrap_or_default();
            return Some(Task::Read { input, file, batch });
        }
        if input_done {
            if !s.flush_started {
                s.flush_started = true;
                s.flush_queue = (0..outputs()).collect();
            }
            if let Some(file) = s.flush_queue.pop_front() {
                s.flushing += 1;
                return Some(Task::Flush(file));
            }
        }
        s.take_write()
    }

    /// The next task for this thread, waiting if there is none yet. `outputs` gives the
    /// number of output files (only asked once all input is processed).
    pub fn next_task(&self, t: &mut Timing, outputs: &dyn Fn() -> usize) -> Task {
        let mut s = self.lock();
        loop {
            if s.aborted {
                return Task::Exit;
            }
            if let Some(task) = self.choose(&mut s, outputs) {
                return task;
            }
            if s.finished() {
                self.cv.notify_all();
                return Task::Exit;
            }
            let starved = s.ready.is_empty() && s.inputs_left > 0 && s.readable().is_none();
            let start = Instant::now();
            s = self.cv.wait(s).unwrap_or_else(|e| e.into_inner());
            let waited = start.elapsed();
            t.idle += waited;
            if starved {
                t.starved += waited;
            }
        }
    }

    /// A Read task finished; an empty batch means the input is exhausted
    pub fn finish_read(&self, input: usize, file: FastqFile, batch: Batch) {
        let mut s = self.lock();
        if batch.is_empty() {
            s.inputs[input] = Input::Done;
            s.inputs_left -= 1;
            s.free.push(batch);
        } else {
            s.inputs[input] = Input::Idle(file);
            s.ready.push_back(batch);
        }
        drop(s);
        self.cv.notify_all();
    }

    /// A Process task finished, with the compressed blocks it made
    pub fn finish_process(&self, batch: Batch, blocks: Vec<(usize, Vec<u8>)>) {
        let mut s = self.lock();
        s.processing -= 1;
        s.free.push(batch);
        for (file, block) in blocks {
            s.push_block(file, block);
        }
        drop(s);
        self.cv.notify_all();
    }

    pub fn finish_flush(&self, file: usize, block: Vec<u8>) {
        let mut s = self.lock();
        s.flushing -= 1;
        s.push_block(file, block);
        drop(s);
        self.cv.notify_all();
    }

    pub fn finish_write(&self, file: usize, bytes: usize) {
        let mut s = self.lock();
        s.writing -= 1;
        s.pending_bytes -= bytes;
        let p = &mut s.pending[file];
        p.writing = false;
        if !p.blocks.is_empty() && !p.queued {
            p.queued = true;
            s.write_queue.push_back(file);
        }
        drop(s);
        self.cv.notify_all();
    }

    /// Stop the run; the first error is the one reported
    pub fn fail(&self, error: String) {
        let mut s = self.lock();
        if s.error.is_none() {
            s.error = Some(error);
        }
        s.aborted = true;
        drop(s);
        self.cv.notify_all();
    }

    pub fn error(&self) -> Option<String> {
        self.lock().error.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn no_outputs() -> usize {
        0
    }

    #[test]
    fn no_inputs_finishes_at_once() {
        let s = Sched::new(0, 4, 1 << 20);
        let mut t = Timing::default();
        assert!(matches!(s.next_task(&mut t, &no_outputs), Task::Exit));
    }

    #[test]
    fn reads_then_processes_then_flushes_then_writes() {
        let s = Sched::new(1, 1, 1 << 20);
        let mut t = Timing::default();
        let one = || 1usize;
        // nothing ready: read first
        let Task::Read { input, file, batch } = s.next_task(&mut t, &one) else { panic!("expected read") };
        assert_eq!(input, 0);
        assert!(file.is_none());
        drop(batch);
        // simulate a batch arriving, then the file ending
        {
            let mut st = s.lock();
            st.inputs[0] = Input::Done;
            st.inputs_left = 0;
            st.ready.push_back(Batch::default());
        }
        let Task::Process(batch) = s.next_task(&mut t, &one) else { panic!("expected process") };
        s.finish_process(batch, vec![(0, vec![1, 2, 3])]);
        // input done: the waiting block is written before the flush
        let Task::Write { file, blocks } = s.next_task(&mut t, &one) else { panic!("expected write") };
        assert_eq!((file, blocks.len()), (0, 1));
        s.finish_write(file, 3);
        let Task::Flush(f) = s.next_task(&mut t, &one) else { panic!("expected flush") };
        s.finish_flush(f, vec![4, 5]);
        let Task::Write { file, .. } = s.next_task(&mut t, &one) else { panic!("expected write") };
        s.finish_write(file, 2);
        assert!(matches!(s.next_task(&mut t, &one), Task::Exit));
        assert!(s.error().is_none());
    }

    #[test]
    fn processing_is_preferred_once_enough_batches_are_ready() {
        let s = Sched::new(1, 4, 1 << 20); // low = 2
        let mut t = Timing::default();
        {
            let mut st = s.lock();
            st.ready.push_back(Batch::default());
        }
        // one batch ready, a file can be read: read
        assert!(matches!(s.next_task(&mut t, &no_outputs), Task::Read { .. }));
        {
            let mut st = s.lock();
            st.inputs[0] = Input::Unopened;
            st.ready.push_back(Batch::default());
        }
        // two ready: process
        assert!(matches!(s.next_task(&mut t, &no_outputs), Task::Process(_)));
    }

    #[test]
    fn a_failure_stops_every_thread() {
        let s = Sched::new(1, 2, 1 << 20);
        s.fail("boom".into());
        let mut t = Timing::default();
        assert!(matches!(s.next_task(&mut t, &no_outputs), Task::Exit));
        assert_eq!(s.error().as_deref(), Some("boom"));
    }
}
