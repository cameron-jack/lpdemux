# lpdemux
LongPlex demultiplexer inspired by Readchop

## Description

lpdemux is a Rust-based DNA/RNA sequence demultiplexer specifically targeted at working with the 
seqWell LongPlex sample multiplexing kit. It attempts to perform similar tasks to the PacBio 
LongPlex workflow (which uses Lima as its demultiplexer) in a single package. It is inspired by 
the excellent demultiplexer Readchop by jiangchen (https://github.com/cherryamme/ReadChop), and 
largely copies their clever approach to multithreading, though it's rebuilt from the ground-up. 
If you need a generic demultiplexer, check out Readchop!

The seqWell LongPlex multiplexing kit provides the user with unique i5 and i7 DNA barcodes for 
each sample. These are comprised of a 10 base barcode and 30 base common adapter sequence for 
each end of a read. Because of the free ligation approach, this results in the following 
paired combinations being possible for sample sequence:

- i5 --- rc(i7)
- i7 --- rc(i5)
- i5 --- rc(i5)
- i7 --- rc(i7)

additionally, the following single-end sequences are possible:
- i7 --- none
- i5 --- none
- none --- rc(i7)
- none --- rc(i5)

These should present as ~75% dual barcoding, ~15% single barcoding. The remaining 10% of 
reads will appear with a mix of no barcodes, disallowed barcode combinations (barcode 
pairs should never have either end reused with another sample), or an "impossible" 
combination, such as i5 --- i5 or rc(i5) --- i5.

These uniquely specific rules make adapting existing demultiplexing tools very difficult, and 
sequence recovery rates will suffer greatly from using a generic tool.

The use of such a short variable barcode with ONT PromethION or Nanopore sequencers, but
the use of long, common adapter sequences very effectively overcomes sequencing variability, 
allowing very reasonable recovery rates.

# Installing lpdemux

Clone the git repository:
`git clone https://github.com/cameron-jack/lpdemux.git`

Install Cargo/Rust if not already present using the instructions here:
https://rustup.rs/

Build the executable for lpdemux:
```bash
cd lpdemux/
cargo build --release
```

The binary executable can be found at: `target/release/lpdemux`

## Usage

### Barcode file

Every demultiplexer requires their own format for barcode sequences, so lpdemux 
attempts to at least keep things simple. Two formats are allowed, for dual-end or 
single-end respectively (note: LongPlex is dual-end only), both tab separators. 
The sample name you give will be used as a prefix for all demultiplexed sequence 
files that match the given combination. All lines beginning with \# are comments 
and will be ignored, including the header lines, which are optional but recommended.

```
#i5	i7	name
CGTAGTACA	GTGTAGTCAGTA	my-sample-1
```
```
#barcode	name
GTCAGACTGTGTACA	my-sample-1
```
Note: barcode and adapter sequences must be provided as a single sequence, and the 
examples given here are nonsense and should not actually be used!

### Running lpdemux

lpdemux is highly multithreaded and very fast. You should run a single instance of it,
passing all input files in one command. `-t/--threads N` sets the number of threads
(default: all available cores, minimum 1).

The threads form one adaptive pool: each thread reads and decompresses input,
searches and trims reads, compresses output, or writes files, wherever work is piling up
at the time. No split between reading, searching and writing needs to be chosen. Output
for each file is compressed in independent ~1 MB gzip blocks, so even one very large
sample is compressed on many threads. The only limit is that one input file is read by
one thread at a time, so several input files read faster than one large one.

At the end of each run, lpdemux reports how the threads spent their time: reading,
searching, compressing, writing, and idle. It also reports how much of the idle time was
spent waiting for input. If that is large, the run is input-bound, and more input files
or faster storage would help. The same figures are written to the -S stats file.

An example command:

`./lpdemux -i test1.fastq.gz test2.fastq.gz test3.fastq.gz -o my_outdir -b barcodes.txt -s -c counts.txt -f -t 16`

This will read the files test1.fastq.gz, test2.fastq.gz and test3.fastq.gz, 
attempt to demultiplex them all using the barcodes found in barcodes.txt and output
them to a directory called my_outdir, which it will make if required.

The other options used here are:
- -s Include sequences with only a single-end barcode. This is safe to do with LongPlex if all other combinations are checked first.
- -c Write the counts for each observed combination of barcodes to this file. Very important for making sure the library worked
- -f Detect barcode fusions, which are any of the known barcode sequences, somehow appearing between the two barcodes (actually within the space between the barcode detection windows at either end of the sequence).

You can see all options and their descriptions by running:
`./lpdemux -h`

These allow you to adjust the discovery window size for the barcodes (default is 
400 bases at each end), the allowable error rate (default 0.2), fusion error rate, etc.

A collection of useful summary counts is written to the screen upon completion. You can
have these written to a file instead using the -S option.

For each sample, the summary includes the N50 and the median read quality of the reads
written to that sample's file (dual- and single-end reads, after barcode removal). A read's
quality is the probability mean of its bases, as MinKNOW reports it: each base's Phred
score (Phred+33 encoding) becomes an error probability, 10^(-Q/10), the probabilities are
averaged, and the average is turned back into a Phred score. The median is taken over all
of the sample's reads. Both are exact. The -S file has them as the
recovered_n50 and recovered_median_quality columns.

e.g.
```
7 samples (i5 + i7), 14 distinct barcodes, 14 orientations searched per end; windows 400,400; error rate 0.2,0.2; 16 threads (adaptive); 1 input file(s)
Reads processed: 100000
  Allowed, dual-end                      72236    72.2%
  Allowed, single-end                    15385    15.4%
  Disallowed barcode combinations         1772     1.8%
  Fusions / chimeras                       744     0.7%
  No barcode found                        9795     9.8%
  Too short (< 100 after removal)           68     0.1%
Fusion rate among reads with an allowed combination: 0.8%
11635 reads were not written anywhere (use -u to keep them)
```

### QC report

`-Q qc.json` writes read length and mean read quality histograms to a JSON file:

- **Passed reads**, per sample: reads written to a sample file, measured as written
  (after barcode removal).
- **Failed reads**, run-wide and per reason: disallowed combination, too short, no
  barcode, and fusion (with -f). These are measured on the whole read.

Lengths are binned on a log scale (20 bins per decade, from below 112 bp up to 89.1 kb
and above). Mean read quality is binned in whole Phred units, from Q0 to Q40 and above.
Each group also has its read and base counts, N50 and median read quality. -Q cannot be
combined with --everything, because then no read is passed or failed.

`scripts/lpdemux_qc_report.py` turns the JSON into a self-contained HTML report. It
needs only the Python 3 standard library, and the HTML works offline:

`python3 scripts/lpdemux_qc_report.py qc.json -o qc_report.html`

The report has four heatmaps: passed read length, failed read length, passed mean read
quality and failed mean read quality. Each has one row per group, and colour shows the
share of that row's reads in each bin. Hover over a cell to see its read count. Summary
and bin-count tables follow the heatmaps.

## Credits
Authors: Cameron Jack, Claude Code
Organisation: ANU Bioinformatics Consultancy, The Australian National University
Date: December 2026
Acknowledgements: Inspired by Readchop by jiangchen


## License
This software (product) is issued with the MIT license

Copyright 2018 The Australian National University

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated 
documentation files (the �Software�), to deal in the Software without restriction, including without 
limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies 
of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED �AS IS�, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE 
WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS 
OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT 
OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
