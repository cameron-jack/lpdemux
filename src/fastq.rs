//! FASTQ reading. Each input file is read by one `FastqFile`; several can run in parallel
//! (one per reader thread), which is where decompression of many files scales.

use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

/// Read buffer per input file. Large, so the decoder is never starved by small reads.
const READ_BUFFER: usize = 4 << 20;

/// One FASTQ record, kept as its original four lines
pub struct Record {
    /// All four lines, newline-terminated
    raw: Vec<u8>,
    seq_start: usize,
    seq_end: usize,
    qual_start: usize,
}

impl Record {
    pub fn seq(&self) -> &[u8] {
        &self.raw[self.seq_start..self.seq_end]
    }

    pub fn len(&self) -> usize {
        self.seq_end - self.seq_start
    }

    /// Append the record to `out`, keeping only `keep` (start, end) of the sequence and
    /// quality. The full range appends the original four lines unchanged.
    pub fn append(&self, keep: (usize, usize), out: &mut Vec<u8>) {
        if keep == (0, self.len()) {
            out.extend_from_slice(&self.raw);
            return;
        }
        out.extend_from_slice(&self.raw[..self.seq_start]); // header line
        out.extend_from_slice(&self.raw[self.seq_start + keep.0..self.seq_start + keep.1]);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&self.raw[self.qual_start + keep.0..self.qual_start + keep.1]);
        out.push(b'\n');
    }
}

fn trimmed_end(raw: &[u8]) -> usize {
    let mut end = raw.len();
    while end > 0 && matches!(raw[end - 1], b'\n' | b'\r') {
        end -= 1;
    }
    end
}

fn read_record<R: BufRead>(reader: &mut R, number: u64) -> Result<Option<Record>, String> {
    let mut raw = Vec::with_capacity(1024);
    let io_err = |e: io::Error| format!("read error near record {}: {}", number, e);

    if reader.read_until(b'\n', &mut raw).map_err(io_err)? == 0 {
        return Ok(None);
    }
    if raw[0] != b'@' {
        return Err(format!("record {}: header line does not start with '@' (is this a FASTQ file?)", number));
    }

    let seq_start = raw.len();
    if reader.read_until(b'\n', &mut raw).map_err(io_err)? == 0 {
        return Err(format!("record {}: file ends after the header line", number));
    }
    let seq_end = trimmed_end(&raw);

    let plus_start = raw.len();
    if reader.read_until(b'\n', &mut raw).map_err(io_err)? == 0 || raw[plus_start] != b'+' {
        return Err(format!("record {}: missing '+' separator line", number));
    }

    let qual_start = raw.len();
    if reader.read_until(b'\n', &mut raw).map_err(io_err)? == 0 && seq_end > seq_start {
        return Err(format!("record {}: file ends before the quality line", number));
    }
    let qual_len = trimmed_end(&raw) - qual_start;
    if qual_len != seq_end - seq_start {
        return Err(format!(
            "record {}: sequence length {} differs from quality length {}",
            number, seq_end - seq_start, qual_len
        ));
    }
    if raw.last() != Some(&b'\n') {
        raw.push(b'\n');
    }
    Ok(Some(Record { raw, seq_start, seq_end, qual_start }))
}

fn open_input(path: &Path) -> Result<Box<dyn BufRead + Send>, String> {
    let open = || File::open(path).map_err(|e| format!("cannot open {}: {}", path.display(), e));
    let mut magic = [0u8; 2];
    let n = open()?.read(&mut magic).map_err(|e| format!("cannot read {}: {}", path.display(), e))?;
    let file = open()?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(READ_BUFFER, MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::with_capacity(READ_BUFFER, file)))
    }
}

/// Fail early if an input file is missing or unreadable
pub fn check_readable<P: AsRef<Path>>(files: &[P]) -> Result<(), String> {
    for f in files {
        open_input(f.as_ref())?;
    }
    Ok(())
}

/// One open FASTQ / FASTQ.GZ file
pub struct FastqFile {
    reader: Box<dyn BufRead + Send>,
    name: String,
    records: u64,
}

impl FastqFile {
    pub fn open(path: &Path) -> Result<Self, String> {
        Ok(Self { reader: open_input(path)?, name: path.display().to_string(), records: 0 })
    }

    /// Up to `max_reads` records, or about `max_bytes` of data, whichever comes first.
    /// An empty batch means the file is finished.
    pub fn next_batch(&mut self, max_reads: usize, max_bytes: usize) -> Result<Vec<Record>, String> {
        let mut batch = Vec::new();
        let mut bytes = 0usize;
        while batch.len() < max_reads && bytes < max_bytes {
            match read_record(&mut self.reader, self.records + 1).map_err(|e| format!("{}: {}", self.name, e))? {
                Some(record) => {
                    self.records += 1;
                    bytes += record.raw.len();
                    batch.push(record);
                }
                None => break,
            }
        }
        Ok(batch)
    }
}
