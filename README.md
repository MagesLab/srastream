# srastream

Restartable, checked conversion of SRA archives to per-read `fastq.gz` files, and
resumable parallel downloads of `.sra` files.

`srastream dump` gives you what `fasterq-dump --split-files --include-technical` + `gzip`
gives you: one gzipped FASTQ per read slot, technical reads (10x barcodes, index reads)
included, numbered the same way. The difference: it writes no uncompressed intermediates,
it is designed to be resumed from its last checkpoint after being killed (`kill -9`, a job
time limit, a node failure), and it checks its output against the archive's read layout
before handing it over to the destination.

## Why

For large runs (e.g. 10x runs of 600-900 M spots, 40-50 GB `.sra`) the usual
`prefetch` → `fasterq-dump` → `gzip` pipeline writes several hundred GB of uncompressed
FASTQ and temporary files before compression even starts (~0.6 TB for 900 M spots of
28+90 bp), spends hours in single-threaded gzip, and starts from scratch after every
interruption. Streaming converters
([fg-sra](https://github.com/fg-labs/fg-sra), [sracha](https://github.com/rnabioco/sracha-rs))
remove the intermediates, but an interrupted conversion still starts over. srastream adds
the missing layer: chunked conversion with durable checkpoints, an engine fallback for
read layouts the fast engine does not write like fasterq-dump, checks, and an atomic
hand-over.

## Installation

```bash
# the external programs (bioconda / conda-forge)
mamba create -n srastream -c conda-forge -c bioconda "python>=3.9,<3.14" "sra-tools>=3" "fg-sra>=0.2.1" pigz
mamba activate srastream
# srastream itself (pure Python, no dependencies)
pip install https://github.com/MagesLab/srastream/archive/refs/tags/v0.3.0.tar.gz
```

or `mamba env create -f environment.yml`. Linux only. Tested with sra-tools 3.4.1,
fg-sra 0.2.1 and Python 3.9 and 3.13.

## Quick start

```bash
# 1. download the run's .sra (parallel, resumable, md5-checked; the normalized .sra that prefetch downloads)
srastream fetch SRR23997135 --outdir sra

# 2. look at its read layout (slots, lengths, technical reads)
srastream info sra/SRR23997135

# 3. convert: 10x R1 (28 bp barcode+UMI) and R2 (cDNA), named as cellranger wants them
srastream dump sra/SRR23997135 --workdir staging/SRR23997135 --threads 8 --require-in-step \
    --read 1=fastq/SRR23997135_S1_L001_R1_001.fastq.gz \
    --read 2=fastq/SRR23997135_S1_L001_R2_001.fastq.gz
```

If step 1 or 3 is interrupted, run the same command again to resume. Exit status 0 means
all of srastream's checks passed and the outputs are in place. Slot numbers are fasterq-dump's: with index
reads (I1, R1, R2) the slots are 1, 2, 3. `--require-in-step` fails instead of writing
slots with different record counts (zero-length reads). `--threads 8` should suit
10x-sized runs (extrapolated from 2-core measurements, see
[thread scaling](docs/benchmarks.md#thread-scaling)).

## Design goals

* **Same records as fasterq-dump**: the decompressed output of every slot is designed to
  have the same records in the same order as `fasterq-dump --split-files
  --include-technical`, `@` lines included. The default engine (fg-sra) writes a bare `+`
  line; with `--engine fastq-dump` the files were byte-identical in our tests.
* **Restartable**: after a `kill -9` the rerun is designed to repeat at most the chunk in flight
  (default 50 M spots) and to produce the same output as an uninterrupted run with the
  same chunk size (byte-identical in our kill tests).
* **Checked**: every chunk is checked against the archive's read layout (records, bases,
  BGZF framing, sizes, first and last record of each slot), the totals against the
  archive's metadata, and the output once more against checksums taken while it was
  written; a mismatch stops the run, and the outputs are handed over only after the checks passed.
* **Bounded resources**: aims to use no uncompressed or temporary files (peak disk = the gzipped
  output; up to twice that while copying: across file systems at the hand-over, or when a run on
  another host takes over from one that may still be running, see
  [design.md](docs/design.md#locking)), ~0.6 GB of memory at 8 threads (measured on 2 cores),
  page cache kept small for memory-limited jobs.
* **Offline conversion**: `dump` is designed not to touch the network; `fetch` selects only
  locations that SDL lists without payRequired and rehydrationRequired, and checks size
  and md5.

Validated on real 10x runs (28+90 and 28+91, I1+R1+R2 with index reads), an Illumina
2×150 run, a 454 run and an SRA Lite archive, against `prefetch` and `fasterq-dump`
([details](docs/benchmarks.md#validation-on-real-runs)). On a 10x run with 2 threads
(measured on a 2-vCPU VM with local SSD, see [speed](docs/benchmarks.md#speed-compared-with-fasterq-dump--gzip)), `dump` converts 0.6-0.7 M spots/s: 4x faster than `fasterq-dump` + `gzip -1` and 2.6x
faster than `fasterq-dump` + `pigz -p 2`, with 40 % of the CPU time and a tenth of the
peak disk.

## Documentation

* [docs/usage.md](docs/usage.md): all options, exit statuses, rerun rules, workflow
  example, threads, download sources, output format and parity details.
* [docs/design.md](docs/design.md): conversion, checks, checkpoints, hand-over, child
  processes, locking, page cache; design goals and limitations.
* [docs/benchmarks.md](docs/benchmarks.md): real-run validation, speed, thread scaling.
* [docs/development.md](docs/development.md): tests; [CHANGELOG.md](CHANGELOG.md).

## Relation to other tools and credits

srastream is a thin, restartable layer; the hard part, decoding SRA's VDB format, is done
by existing tools, which it runs by spot range:

* [sra-tools / ncbi-vdb](https://github.com/ncbi/sra-tools) (NCBI, public domain):
  `fasterq-dump`, `fastq-dump` (srastream's fallback engine), `vdb-dump`, `sra-stat`,
  `prefetch`, and the SDL location service.
* [fg-sra](https://github.com/fg-labs/fg-sra) (Fulcrum Genomics, MIT): fast, ordered,
  multi-threaded FASTQ/BGZF on NCBI's decoder. srastream's default engine; srastream adds
  checkpoints, per-slot checks and the fallback for layouts fg-sra does not write like
  fasterq-dump.
* [sracha](https://github.com/rnabioco/sracha-rs) (RNA Bioscience Initiative, MIT): a
  pure-Rust SRA reader and converter with resumable downloads, but no resumable
  conversion (as of 0.10.1).
* Related: [xsra](https://github.com/ArcInstitute/xsra), [kingfisher](https://github.com/wwood/kingfisher-download),
  [parallel-fastq-dump](https://github.com/rvalieris/parallel-fastq-dump), [fastq-dl](https://github.com/rpetit3/fastq-dl).

## License

MIT, see [LICENSE](LICENSE).

No warranty: srastream is provided as is (see LICENSE). The checks above reduce the
chance of silent errors but do not replace your own; validate outputs that matter for
your analysis, e.g. by comparing record counts with the archive metadata.
