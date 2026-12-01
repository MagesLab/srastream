# Changelog

## 0.3.0 - 2026-11-26

First public release.

### Features

- `srastream dump SRA_PATH --workdir STAGING --read SLOT=DEST... --threads N`: converts a
  local `.sra`/`.sralite` (or a prefetch output directory) to one gzipped FASTQ per
  requested read slot, numbered as by `fasterq-dump --split-files --include-technical`,
  technical reads included, without uncompressed intermediates.
  - Chunked conversion (default 50 M spots per chunk) with a checkpoint after every
    chunk; rerun the same command to resume from the last checkpoint after a crash,
    `kill -9`, SIGTERM or a job time limit.
  - Engines: fg-sra (default; multi-threaded BGZF, bare `+` lines) and `fastq-dump`
    (`--engine fastq-dump`); with fg-sra, chunks whose layout fg-sra does not write like
    fasterq-dump are converted with fastq-dump automatically.
  - Checks per chunk (records and bases against a layout scan of the archive, BGZF
    framing, uncompressed sizes, first and last record of each slot) and at the end
    (totals against the archive's stored counts; the output read once and compared with
    the CRC-32 of each chunk's bytes, recorded in the checkpoint when they were written);
    the outputs are handed over to DEST (hard link or copy, then rename) only after the
    checks passed.
  - `--require-in-step`: fail if a requested slot has zero-length reads, whose records
    would be omitted (as by fasterq-dump), before converting the chunk (or converting it
    again). Recommended for cellranger.
  - `--accept-metadata-mismatch`: accept the output when the archive's stored spot or
    base counts disagree with its reads.
  - Rerun rules: changed input or arguments discard the old progress with a warning; a
    deterministic final-check failure is recorded in `<STAGING>.failed-state.json` so
    that repeated runs stop early instead of converting again.
  - One process per STAGING: `flock` plus an owner file with a heartbeat (host, boot id,
    PID namespace, token), which also keeps runs on different nodes apart where `flock`
    works only within a node or not at all, and runs with and without `flock` apart from
    each other; exit status 75 when another srastream holds the lock. A holder whose lock
    was taken over (suspended for longer than 60 s) stops writing and exits with 75.
  - Every run writes, checks and hands over only partial files of its own generation. A
    resume renames the checkpoint's files to its generation when their last holder
    released STAGING, completed the conversion or exited on the same host; otherwise
    (another host or PID namespace, with or without `flock`) it continues in checked
    copies, after checking the free space, so that late writes of the old holder go to
    files nobody uses. Files of other generations are removed.
  - Bounded page cache for jobs whose memory limit includes it.
  - Child processes run in process groups of their own under a small supervisor, so
    that they are stopped together with srastream; a child killed by a signal is
    reported with that signal (SIGKILL: out of memory?), and an out-of-memory kill in the
    job's memory cgroup during the chunk is mentioned.
- `srastream fetch ACC --outdir DIR --connections N --source auto|aws|ncbi`: parallel
  HTTP Range download of a run's normalized `.sra` (the file prefetch downloads) to
  `DIR/ACC/ACC.sra`, resolved through NCBI's SDL API. Selects only locations that SDL
  lists without payRequired/rehydrationRequired (AWS Open Data, falling over to NCBI);
  resumable from fsynced 64 MiB segments; size and md5 are checked at the end; slow
  connections are dropped and resumed (`--min-speed`, `--min-speed-time`); SRA Lite
  only with `--allow-lite`; free disk space is checked first. A partial download from
  another URL is continued only if an md5 known for both says it is the same file; a
  fetch whose lock was taken over exits with 75 without discarding or renaming its file.
- `srastream info SRA_PATH`: the archive's read layout as JSON (slots, read types,
  lengths, whether fg-sra can convert it).
- Missing programs are reported together, with an install hint, before anything is
  created; a run refused before its first checkpoint removes the directories it created.
  Errors are one line on stderr; exit statuses 0/1/2/75/128+N (2 also for invalid
  arguments found after parsing, e.g. a malformed `--read`).
- Continuous integration (GitHub Actions: Python 3.9 and 3.13 with sra-tools 3.4.1,
  fg-sra 0.2.1 and pigz); a conda recipe draft in `recipe/`.

### Known limitations

- Linux only.
- The per-chunk checks of fg-sra output do not inflate the output; a record whose bases
  were altered in place without changing lengths would not be noticed (see
  docs/design.md).
- The fastq-dump engine and fallback chunks are single-threaded in `fastq-dump`
  (0.05-0.18 M spots/s on the validation runs); a chunk with a single zero-length read
  is converted entirely by fastq-dump.
- Aligned (cSRA) archives, PacBio/Nanopore runs and archives that need external
  reference sequences have not been tested.
- Thread scaling beyond 2 vCPUs is extrapolated, not measured
  (docs/benchmarks.md).
- Existing DESTs are not treated as done: without STAGING the conversion is redone and
  the DESTs replaced.
- Runs on different nodes are kept apart by the owner file's heartbeat (srastream cannot
  tell whether `flock` works across nodes): a rerun on another node after a SIGKILL or a
  node failure waits until the owner file is evidently stale (up to ~70 s) and continues
  in a checked copy of the partial files (which needs their size in free space); one
  STAGING per job is the intended use (docs/design.md#locking).
- A failed checksum in the final check discards the whole conversion, not only the chunks
  after the last good one.
- A resumed run checks the partial files' sizes, not their content; the content is
  checked once, before the hand-over.
