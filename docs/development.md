# Development

## Tests

```bash
mamba create -n srastream-dev -c conda-forge -c bioconda python=3.13 sra-tools=3.4.1 fg-sra=0.2.1 pigz
mamba activate srastream-dev
pip install -e '.[test]'
pytest                   # all tests, ~11 min on 2 cores
pytest -m 'not slow'     # without the random-kill tests
```

The end-to-end tests need sra-tools (including the loaders `latf-load`, `fastq-load`,
`kar`, `vdb-copy`), fg-sra and pigz on `PATH`. Without them they are skipped, and pytest
says so in a banner at the start and at the end; `SRASTREAM_REQUIRE_TOOLS=1` turns that
into an error (the CI does this). Synthetic archives are generated at test time (nothing
binary is committed). The CI (`.github/workflows/ci.yml`) runs the suite with Python 3.9
and 3.13.

* **Parity:** 9 synthetic layouts × 2 engines against `fasterq-dump --split-files
  --include-technical`, record by record: 2 reads (28+150), 3 and 4 reads with technical
  index reads (8,26,91 and 10,10,28,90), 4 biological reads, a technical barcode read,
  zero-length reads, variable read lengths, original read names kept or not, single-read
  runs, and an SRA-Lite-like archive (`.sralite`, synthesised qualities).
* **Per-slot checks:** an fg-sra wrapper that swaps its `-1`/`-2` outputs (different and
  equal read lengths, with and without names, one or two slots) is caught and every chunk
  redone with fastq-dump; dropped records, truncation and swapped equal-length slots on
  synthetic BGZF streams; genuine fg-sra output passes on all layouts.
* **Layout scan:** the block-wise line counting against `collections.Counter`, and a
  scan split over several `vdb-dump` processes against a single one.
* **Robustness:** symlinked archives, `flock` unavailable (stale and live fallback locks,
  a holder on another host killed a moment ago or alive, a holder in another PID
  namespace, the race of two waiters breaking a stale lock, a holder whose lock was taken
  over - also when its engine fails first - and a suspended holder that wakes up and goes
  on writing after another host took over: the new holder's output must be correct;
  resumes on other hosts after SIGTERM (no copy) and SIGKILL (checked copy)), a `flock`
  that works only within a node (simulated: the other node's holder is kept apart by its
  owner file, and a suspended one is fenced off), `flock` and lock-file holders excluding
  each other, a complete conversion resumed elsewhere without copying, free space checked
  before a take-over copy, files of other generations removed, a signal right after the
  take-over checkpoint, a kill while renaming the partial files, two runs adopting the
  same checkpoint (one stops), lock leftovers of gone processes removed, changed
  bytes in a partial file caught by the checksums, lock errors, unwritable DEST, DESTs
  equal by real path, missing programs (`dump` and `info`), cross-file-system hand-over
  resumed without copying again or failing without leaving its temporary file, failed
  verification (archive metadata: kept, fails fast, can be accepted; output: discarded,
  a repeated identical failure stops the next run, a kill right after recording the
  failure), `--require-in-step` (also refused before a chunk would be redone), truncated
  partials, a STAGING left with only its lock file, a refused run leaving no directories,
  children writing 1 MB to stderr, a write error of a partial (injected ENOSPC, and a
  full tmpfs where it can be mounted) for both engines, layout scans of strongly variable
  read lengths in bounded memory.
* **Child processes:** no descendant survives a SIGKILL or SIGTERM of srastream at engine
  start, in the middle of a chunk or during a layout scan (both engines; the real bioconda
  driver programs and a driver whose child keeps running); descendants are found by a tag
  in their environment, since they are reparented when srastream dies. The supervisor
  passes on exit statuses and signals (SIGKILL included, reported as such) and kills the
  group of a driver; a SIGKILLed supervisor does not leave its program running.
* **Restarts:** `SRASTREAM_TEST_KILL=<point>[:<n>[:TERM]]` makes the process SIGKILL (or
  SIGTERM) itself at a named point: inside the engine (after the n-th write to a
  partial), at engine start, at the start of a layout scan, after the data fsync, after
  writing the checkpoint's temporary file (before the rename), after the checkpoint,
  after marking completion, after placing the first DEST, during cleanup, after removing
  the marker. Each is resumed and compared byte for byte with an uninterrupted run. Also:
  SIGKILL of the whole process group at random moments until the run completes, for both
  engines (marked `slow`; the kill window is scaled from an uninterrupted run and widened
  when a run made no progress, so a loaded machine does not make it fail); SIGTERM;
  deleting a placed DEST after a kill during the hand-over; changed arguments; changed
  chunk size; lock; foreign STAGING; no network access.
* **fetch:** a local Range server (`tests/rangeserver.py`) injecting dropped connections,
  slow and trickling responses, short bodies, wrong `Content-Range`, HTTP 503, ignored
  Range, corrupted bytes (md5), objects changing between and during runs (ETag/If-Range),
  truncated SDL responses; SIGKILL at named points and at random moments; SDL resolution
  from recorded responses (`tests/fixtures`: a large public 10x run, SRR29685223, and an inline one with an
  `.sraalign` file); fall-over from a missing, failing or md5-mismatching AWS location to
  NCBI; concurrent fetches; a fetch whose lock is taken over (exit 75, no rename, its
  `.part` not discarded when the object changed); a
  partial download from another URL without md5 (started over); free space; accession
  validation before anything is created; md5 check of an existing file; a progress file
  left after the rename.

Test hooks and tuning variables (environment, used by the tests; not needed otherwise):
`SRASTREAM_TEST_KILL` (above; also `:STOP` to suspend the process; further points:
`state_replaced` right after a checkpoint rename, `partial_renamed` after each partial
file renamed to the run's generation), `SRASTREAM_TEST_FAIL=<point>:<n>:<ERRNO>` (an OSError at
the n-th write to a partial, `partial_write`, or of the hand-over copy, `copy_write`), `SRASTREAM_TEST_NO_HARDLINK` (hand-over as across file
systems), `SRASTREAM_TEST_FLOCK_ERRNO` (`flock` fails with that errno),
`SRASTREAM_TEST_HOSTNAME` (the host name the lock records: "another host"),
`SRASTREAM_TEST_TAG` (marks descendants); `SRASTREAM_LOCK_WAIT` (10 s),
`SRASTREAM_LOCK_HEARTBEAT` (5 s), `SRASTREAM_LOCK_STALE` (60 s),
`SRASTREAM_SEGMENT_BYTES` (fetch segment, 64 MiB), `SRASTREAM_RETRY_BASE` (fetch
backoff), `SRASTREAM_SDL_URL` (SDL endpoint).

The real-run validation in [benchmarks.md](benchmarks.md#validation-on-real-runs) is not
part of the test suite (it downloads several GB).

## Benchmark scripts

* [`bench/threads.py`](../bench/threads.py) `ARCHIVE WORKDIR --threads 1,2,4,8,16`:
  `dump` at several thread counts, with wall time, CPU time per stage and peak RSS. Run it
  on a node with as many cores as the largest thread count.
* [`bench/bench.py`](../bench/bench.py) `ARCHIVE WORKDIR`: `dump` against
  `fasterq-dump` + `gzip`/`pigz` and bare `fg-sra`, at several chunk sizes.
* [`bench/fetch_bench.py`](../bench/fetch_bench.py) `WORKDIR`: `fetch` throughput against
  the local test server with throttled connections.

All need `srastream`, sra-tools and fg-sra on `PATH`.
