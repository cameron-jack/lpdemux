//! FASTQ reading. Each input file is read by one `FastqFile`, used by one thread at a time
//! (several files can be read in parallel, which is where decompression scales). Records
//! are read into reusable `Batch` buffers.

use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

/// Read buffer per input file. Large, so the decoder is never starved by small reads.
const READ_BUFFER: usize = 4 << 20;

/// Where one record lies in a batch's buffer (absolute offsets into `Batch::data`)
#[derive(Clone, Copy)]
struct RecIdx {
    start: usize,
    seq_start: usize,
    seq_end: usize,
    qual_start: usize,
    end: usize,
}

/// A batch of records stored back to back in one buffer. Batches are reused: `fill` clears
/// the batch but keeps its allocations, so reading needs no allocation per record.
#[derive(Default)]
pub struct Batch {
    data: Vec<u8>,
    recs: Vec<RecIdx>,
}

impl Batch {
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    pub fn iter(&self) -> impl Iterator<Item = Record<'_>> {
        self.recs.iter().map(move |r| Record {
            raw: &self.data[r.start..r.end],
            seq_start: r.seq_start - r.start,
            seq_end: r.seq_end - r.start,
            qual_start: r.qual_start - r.start,
        })
    }

    fn clear(&mut self) {
        self.data.clear();
        self.recs.clear();
    }
}

/// One FASTQ record, a view of its original four lines in a `Batch`
pub struct Record<'a> {
    /// All four lines, newline-terminated
    raw: &'a [u8],
    seq_start: usize,
    seq_end: usize,
    qual_start: usize,
}

impl Record<'_> {
    pub fn seq(&self) -> &[u8] {
        &self.raw[self.seq_start..self.seq_end]
    }

    pub fn len(&self) -> usize {
        self.seq_end - self.seq_start
    }

    /// The quality line, without its newline (same length as the sequence)
    pub fn qual(&self) -> &[u8] {
        &self.raw[self.qual_start..self.qual_start + self.len()]
    }

    /// Append the record to `out`, keeping only `keep` (start, end) of the sequence and
    /// quality. The full range appends the original four lines unchanged.
    pub fn append(&self, keep: (usize, usize), out: &mut Vec<u8>) {
        if keep == (0, self.len()) {
            out.extend_from_slice(self.raw);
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

/// Read one record onto the end of `data`
fn read_record<R: BufRead>(reader: &mut R, number: u64, data: &mut Vec<u8>) -> Result<Option<RecIdx>, String> {
    let start = data.len();
    let io_err = |e: io::Error| format!("read error near record {}: {}", number, e);

    if reader.read_until(b'\n', data).map_err(io_err)? == 0 {
        return Ok(None);
    }
    if data[start] != b'@' {
        return Err(format!("record {}: header line does not start with '@' (is this a FASTQ file?)", number));
    }

    let seq_start = data.len();
    if reader.read_until(b'\n', data).map_err(io_err)? == 0 {
        return Err(format!("record {}: file ends after the header line", number));
    }
    let seq_end = start + trimmed_end(&data[start..]);

    let plus_start = data.len();
    if reader.read_until(b'\n', data).map_err(io_err)? == 0 || data[plus_start] != b'+' {
        return Err(format!("record {}: missing '+' separator line", number));
    }

    let qual_start = data.len();
    if reader.read_until(b'\n', data).map_err(io_err)? == 0 && seq_end > seq_start {
        return Err(format!("record {}: file ends before the quality line", number));
    }
    let qual_len = (start + trimmed_end(&data[start..])).saturating_sub(qual_start);
    if qual_len != seq_end - seq_start {
        return Err(format!(
            "record {}: sequence length {} differs from quality length {}",
            number, seq_end - seq_start, qual_len
        ));
    }
    if data.last() != Some(&b'\n') {
        data.push(b'\n');
    }
    Ok(Some(RecIdx { start, seq_start, seq_end, qual_start, end: data.len() }))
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

    /// Refill `batch` with up to `max_reads` records, or about `max_bytes` of data,
    /// whichever comes first. An empty batch means the file is finished.
    pub fn fill(&mut self, batch: &mut Batch, max_reads: usize, max_bytes: usize) -> Result<(), String> {
        batch.clear();
        while batch.recs.len() < max_reads && batch.data.len() < max_bytes {
            match read_record(&mut self.reader, self.records + 1, &mut batch.data).map_err(|e| format!("{}: {}", self.name, e))? {
                Some(rec) => {
                    self.records += 1;
                    batch.recs.push(rec);
                }
                None => break,
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn batch_of(text: &str) -> Result<Batch, String> {
        let mut file = FastqFile { reader: Box::new(io::Cursor::new(text.as_bytes().to_vec())), name: "test".into(), records: 0 };
        let mut batch = Batch::default();
        file.fill(&mut batch, 100, 1 << 20)?;
        Ok(batch)
    }

    #[test]
    fn records_are_split_and_trimmed() {
        let b = batch_of("@r1\nACGTAC\n+\nIIIIII\n@r2\nGG\n+\nII").unwrap();
        assert_eq!(b.len(), 2);
        let recs: Vec<Record> = b.iter().collect();
        assert_eq!(recs[0].seq(), b"ACGTAC");
        assert_eq!(recs[0].qual(), b"IIIIII");
        assert_eq!(recs[1].qual(), b"II");
        assert_eq!(recs[1].seq(), b"GG");
        let mut out = Vec::new();
        recs[0].append((1, 4), &mut out);
        assert_eq!(out, b"@r1\nCGT\n+\nIII\n");
        out.clear();
        recs[1].append((0, 2), &mut out); // missing final newline is added
        assert_eq!(out, b"@r2\nGG\n+\nII\n");
    }

    #[test]
    fn batches_are_reused_and_limited() {
        let text = "@a\nAC\n+\nII\n".repeat(5);
        let mut file = FastqFile { reader: Box::new(io::Cursor::new(text.into_bytes())), name: "t".into(), records: 0 };
        let mut batch = Batch::default();
        file.fill(&mut batch, 2, 1 << 20).unwrap();
        assert_eq!(batch.len(), 2);
        file.fill(&mut batch, 2, 1 << 20).unwrap();
        file.fill(&mut batch, 2, 1 << 20).unwrap();
        assert_eq!(batch.len(), 1);
        file.fill(&mut batch, 2, 1 << 20).unwrap();
        assert!(batch.is_empty());
    }

    #[test]
    fn malformed_records_are_reported() {
        assert!(batch_of("r1\nAC\n+\nII\n").err().unwrap().contains("'@'"));
        assert!(batch_of("@r1\nAC\n-\nII\n").err().unwrap().contains("'+'"));
        assert!(batch_of("@r1\nACG\n+\nII\n").err().unwrap().contains("differs"));
        assert!(batch_of("@r1\nACG\n+\n").err().unwrap().contains("before the quality"));
    }
}
