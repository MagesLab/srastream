# Usage

* [dump](#dump) - exit status - rerun rules - workflow example - threads
* [fetch](#fetch) - sources and fall-over - slow connections - progress files
* [info](#info)
* [Output format and parity with fasterq-dump](#output-format-and-parity-with-fasterq-dump)

How `dump` works inside (checks, checkpoints, hand-over, locking, page cache) is described
in [design.md](design.md); measurements are in [benchmarks.md](benchmarks.md).

## dump

```
srastream dump SRA_PATH --workdir STAGING --read SLOT=DEST [--read SLOT=DEST ...]
               [--threads N] [--chunk-spots N] [--level L] [--engine fg-sra|fastq-dump]
               [--require-in-step] [--accept-metadata-mismatch] [-v]
```

* `SRA_PATH`: a local `.sra`/`.sralite` file, or a prefetch (or `srastream fetch`) output
  directory holding exactly one `*.sra`/`*.sralite` file. `dump` does not download anything.
* `--read SLOT=DEST`: write read slot `SLOT` to `DEST` (gzip). Slots are numbered from 1 as
  in fasterq-dump's `<acc>_<SLOT>.fastq` with `--split-files --include-technical`: the
  position of the read in the spot, technical reads included. Slots not listed are not
  written (but still read). `srastream info` shows the slots of an archive. DESTs are
  compared by their real paths: two slots cannot name the same file (also not through
  `..` or a symlink), and a DEST cannot be the archive or lie inside STAGING.
* `--workdir STAGING`: partial outputs and the checkpoint are kept here, not next to DEST
  (only the final hand-over uses a hidden temporary file next to DEST). Removed on success.
  Use one path per run, on the file system of DEST, so that the hand-over is a rename.
* `--threads N` (default: the CPUs available to the process): see [Threads](#threads).
* `--chunk-spots N` (default 50 000 000): spots per checkpointed chunk. After a crash the
  rerun repeats at most the chunk in flight (by design); each chunk costs ~0.7 s extra.
* `--level L`: gzip level, default 1.
* `--engine fg-sra|fastq-dump`: see [deflines](#output-format-and-parity-with-fasterq-dump).
* `--require-in-step`: fail if a requested slot has zero-length reads. Like fasterq-dump,
  srastream omits such reads from their slot's file, so the files would not be record for
  record in step (see [zero-length reads](#output-format-and-parity-with-fasterq-dump)).
  Checked per chunk, before the chunk is converted where the layout scan is ready (and
  before a chunk would be converted again with fastq-dump), and again at the end. **Recommended for cellranger** and other tools that read the files of
  a run in parallel. Off by default (output then as fasterq-dump's, with a warning).
* `--accept-metadata-mismatch`: accept the output although the archive's stored spot or
  base count (`sra-stat`) disagrees with its reads (see [verification](design.md#overview)).
* `-v`: debug logging (before or after the subcommand).

The programs `dump` needs (`vdb-dump`, `sra-stat`, `fastq-dump`, with the default engine
`fg-sra`; `pigz` if available) are checked before anything is created; all missing ones
are named in one message with an install hint.

10x example (R1 = 28 bp barcode+UMI, R2 = cDNA, file names as cellranger wants them):

```bash
srastream dump sra/SRR23997135 --workdir staging/SRR23997135 --threads 8 --require-in-step \
    --read 1=fastq/SRR23997135_S1_L001_R1_001.fastq.gz \
    --read 2=fastq/SRR23997135_S1_L001_R2_001.fastq.gz
```

With index reads (e.g. I1, R1, R2 = 8, 26, 134 bp, as in SRR24301837) use
`--read 1=..._I1_001.fastq.gz --read 2=..._R1_001.fastq.gz --read 3=..._R2_001.fastq.gz`;
check the layout with `srastream info` first.

If a run is interrupted, run the same command again to resume. Exit status 0 means all of
srastream's checks passed and every DEST is in place; otherwise a message on stderr says
what went wrong.

### Exit status

| status | meaning |
|---|---|
| 0 | success: all checks passed and every DEST is in place (`fetch`: the file is in place, size and md5 matched) |
| 1 | error, with a one-line message on stderr (progress up to the last checkpoint stays in STAGING unless the message says otherwise; rerun to resume). A program killed by a signal is named with it (SIGKILL often means that a memory limit was hit), and an out-of-memory kill counted in the job's memory cgroup during the chunk is mentioned |
| 2 | invalid command line: a usage message, or an argument found invalid after parsing (e.g. a malformed `--read`, two slots with the same DEST, a DEST inside STAGING, not a run accession) |
| 75 | another srastream holds the lock on STAGING (or `DIR/ACCESSION`), or took it over from this run: retry later |
| 128 + N | stopped by signal N, e.g. 143 for SIGTERM (a job time limit); rerun to resume from the last checkpoint |

On SIGTERM (or SIGINT) srastream stops the engine, the compressors and the layout scans
(every child runs in a process group of its own, which is killed as a whole), and exits.

### Rerun rules

* Same input (size and a hash of three 1 MiB samples of the archive), same accession (the
  file name as given: a symlink's own name, as for fasterq-dump), same slots, engine and
  level: resume. `--threads` and `--chunk-spots` may change between runs.
* Anything else differs: the old progress is discarded **with a warning naming the
  difference**, and the conversion starts over.
* STAGING exists but was not created by srastream (no marker file) and holds anything
  but srastream's lock files (`.lock`, `.lock.owner`, `.lock.owner.tmp.*`,
  `.lock.owner.stale.*`): refuse. A second srastream on the same STAGING: refuse with
  exit status 75 after waiting up to 10 s (`SRASTREAM_LOCK_WAIT`). Besides `flock`, the
  holder keeps an owner file with a heartbeat (`.lock.owner`), which also keeps runs on
  different nodes apart where `flock` works only within a node (Lustre `localflock`, NFS
  `local_lock`/`nolock`) or does not work at all (e.g. Lustre mounted without `flock`, NFS
  without a lock daemon; srastream says so). The owner file of a process on another node
  (or in another PID namespace, e.g. a container) is waited for until it is evidently
  stale (at most ~70 s), so that a retry right after a crash on another node can take the
  lock. If that process may still be running, the rerun continues in copies of the
  partial files (logged, with the size copied; free space for them is checked first; see
  [design.md](design.md#locking)). Even so, use one job at a time per STAGING.
* A partial file shorter than the checkpoint says (truncated by something else): the
  progress is discarded and the conversion starts over, with a warning.
* DESTs already exist and STAGING is gone: the conversion is redone and the DESTs are
  replaced atomically at the end. srastream does not treat existing DESTs as "done": that
  is the caller's (the workflow engine's) decision.
* The final verification failed: if the archive's stored totals disagree with its reads,
  the output stays in STAGING and a rerun fails again in seconds (accept it with
  `--accept-metadata-mismatch`); any other failure (including output bytes that no longer
  match the checksums recorded when they were written) discards the progress and is
  recorded in `<STAGING>.failed-state.json` next to STAGING. The next run converts again; if that
  fails with the same problems, later runs stop at once (delete that file to try once
  more). A successful run removes it.

### Workflow example (Snakemake)

STAGING must not be an output, or Snakemake would delete it after a failure:

```python
rule sra_to_fastq:
    input: "sra/{acc}"                       # prefetch / srastream fetch output directory
    output:
        r1="fastq/{acc}_S1_L001_R1_001.fastq.gz",
        r2="fastq/{acc}_S1_L001_R2_001.fastq.gz",
    params: staging=lambda w: f"staging/{w.acc}"
    threads: 8
    shell: "srastream dump {input} --workdir {params.staging} --threads {threads} "
           "--require-in-step --read 1={output.r1} --read 2={output.r2}"
```

### Threads

`--threads N` is passed to fg-sra, which decodes, formats and compresses batches of
spots on all N worker threads (plus one writer thread per output). srastream itself
adds, per chunk: one relay thread per requested slot (copies fg-sra's output into the
partial files and follows its BGZF framing), and the layout scan of the next chunk
(`vdb-dump`, one process per 3 threads). The parts that do not scale with N (srastream's
relay, the per-chunk checks and checkpoint) are ~3 % of the CPU time. With the
fastq-dump engine (or fallback chunks), `fastq-dump` is single-threaded and each slot's
output is compressed by `pigz -p N/slots`.

For 10x runs the conversion needs ~2.6-3 CPU-seconds per million spots. Measured on 2
cores; **extrapolated** from that, it should run at ~0.35 M spots/s per thread until the
storage becomes the limit (per million spots ~37 MB read, ~71 MB written).
Recommendation (extrapolated): **`--threads 8`** for 10x-sized runs (4 if cores are
scarce; 16 only on fast storage), with ~2 GB of memory. With `--engine fastq-dump`, 4
threads are enough. Measurements, the extrapolation and its caveat:
[benchmarks.md](benchmarks.md#thread-scaling); `bench/threads.py` measures it on your
own nodes.

## fetch

```
srastream fetch ACCESSION --outdir DIR [--connections N] [--source auto|aws|ncbi]
                [--min-speed BYTES_PER_S] [--min-speed-time S]
                [--url URL --md5 HEX --size BYTES] [--allow-lite]
```

`ACCESSION` must be a run accession: `SRR`, `ERR` or `DRR` followed by digits (lower case
is accepted). Studies, samples and experiments (SRP/SRS/SRX, GSE/GSM, PRJ..., ...) can
hold several runs and are refused with a message; look up their runs first. Like the SDL
resolution, this is checked before anything is created.

Downloads the run's normalized `.sra` with N parallel HTTP Range connections (default 8)
to `DIR/ACCESSION/ACCESSION.sra` (the layout of a prefetch output directory, which `dump`
accepts). In our tests the file was byte-identical to what `prefetch` downloads (same md5). The URL,
size and md5 come from NCBI's SDL API
(`https://trace.ncbi.nlm.nih.gov/Traces/sdl/2/retrieve?acc=...&accept-alternate-locations=yes`,
the service prefetch uses); with `--url` no SDL query is made (`--md5`, `--size` optional:
without md5 only the size is checked, without size it comes from the server).

`fetch` selects only locations that SDL lists without `payRequired` and
`rehydrationRequired` (cold storage); others are skipped. It uses only the run's own
archive files (`ACC`/`ACC.sra`, Lite:
`ACC.lite`/`ACC.sralite`; other files of type `sra`, such as `ACC.sraalign`, are
skipped). SRA Lite (constant qualities) only with `--allow-lite`, and only if no
normalized `.sra` is available from the allowed sources; it is saved as
`DIR/ACCESSION/ACCESSION.sralite`.

### Sources

* `aws`: the AWS Open Data copy (`sra-pub-run-odp`; SDL service `s3`, listed by SDL
  without `payRequired`). This is where the normalized file of most runs is listed. The
  speed of a single connection can be low; several connections make up for it.
* `ncbi`: NCBI's own servers (SDL service `ncbi`). For most runs NCBI lists only the
  SRA Lite file there, so `--source ncbi` usually needs `--allow-lite`; without it the
  error message lists what is available.
* `auto` (default): `aws`; if SDL lists no `aws` location, or it fails persistently -
  HTTP errors (403/404 and other client errors after 3 attempts, server errors after 10),
  repeated connection failures (refused, reset, timed out, dropped, garbled; 10 attempts
  per request), Range requests ignored - or the downloaded file does not match its md5,
  `ncbi` is tried if SDL lists the same (normalized) file there. Both serve the same file
  (same size and md5), so `ncbi` continues the same `.part` (after an md5 mismatch the
  `.part` is gone and it starts over). `auto` does not switch between the normalized file
  and Lite. A connection that is merely slow is not a failure (see below). The log names
  the source used (`normalized .sra from aws (...)`, `falling over to ncbi`).

Check the transfer speed from a compute node first, e.g.
`curl -r 0-1073741823 -o /dev/null -w '%{speed_download}\n' https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR23997135/SRR23997135`.

### Slow connections

A connection that delivers less than `--min-speed` (default 100k = 100 000 bytes/s,
`k`/`M` suffixes allowed, 0 = off) averaged over `--min-speed-time` seconds (default 60)
is dropped and its request resumed from the byte where it stopped, like curl's
`--speed-limit`/`--speed-time`; a connection that trickles a byte now and then does not
stall the download. A request that stays too slow for 10 attempts in a row (the count
restarts after an attempt that got 1 MiB further) fails the download (no fall-over).

### Progress, resume, checks

`ACCESSION.sra.part` (a sparse file of the final size, written with `pwrite`; nothing is
reserved on disk, the free-space check below comes first) and
`ACCESSION.sra.part.progress.json` listing the finished 64 MiB segments; a segment is
listed only after its bytes are fsynced, and the list is replaced atomically. A rerun
resumes with the missing segments; failed requests are retried with backoff. The
progress file also records the URL, size and md5, and the ETag and Last-Modified of the
first response from each URL; resumed requests send `If-Range`, and every response is
compared: if the object changed on the server, the download starts over, with a log line.
A partial download from another URL is continued only if an md5 known for both says it
is the same file (as with `--source auto` falling over); otherwise it starts over.

At the end the size and md5 are checked and the file is renamed into place. An md5
mismatch deletes the `.part` (the data is wrong somewhere) but is recorded in the
progress file and logged by later runs; a URL that delivered the same wrong content (same
md5) twice is not downloaded from again - with `--source auto` the other source is used if
there is one, otherwise the run fails at once (delete the progress file to force a new
attempt). Free disk space is checked before anything is allocated.

If `DIR/ACCESSION/ACCESSION.sra` already exists with the expected size, a rerun checks
its md5 (when known) and does nothing else; a progress file left by a run killed just
after the rename is removed. A file of the wrong size or md5 is an error (remove it to
download again).

One fetch per `DIR/ACCESSION` at a time: a second one waits up to 10 s for the lock
(`DIR/ACCESSION/.srastream-fetch.lock` and `.srastream-fetch.lock.owner`, removed at the
end) and then fails with exit status 75. A fetch whose lock file was taken over stops with
exit status 75; it neither discards nor renames its file.

Proxies: `HTTPS_PROXY`/`https_proxy`/`NO_PROXY`; CA bundle: `SSL_CERT_FILE`,
`REQUESTS_CA_BUNDLE` or `CURL_CA_BUNDLE`.

## info

`srastream info SRA_PATH [--spots N]` prints JSON: accession, spot count and id range,
stored totals, and per slot the read type, non-empty/empty reads and length statistics of
the first N spots (default 100 000, 0 = all), the distinct layouts, and whether fg-sra can
convert them.

## Output format and parity with fasterq-dump

The decompressed DEST of slot *i* is designed to have the same records, in the same order,
as `fasterq-dump --split-files --include-technical`'s `<acc>_<i>.fastq`. In our tests on
real runs (10x 28+90 with original
read names, 10x I1+R1+R2 with technical index reads, 10x 28+91, Illumina 2x150, 454 with
variable lengths and zero-length reads, an SRA Lite archive; see
[benchmarks.md](benchmarks.md#validation-on-real-runs)) and on synthetic archives with
other layouts (see [development.md](development.md)) the sequences, qualities and `@`
lines were identical.

**Deflines.** fasterq-dump writes `@<acc>.<spot> <name> length=<len>` and repeats it on
the `+` line, where `<name>` is the original read name if the archive kept names,
otherwise the spot number, and `<acc>` comes from the file name.

| engine | `@` line | `+` line |
|---|---|---|
| `fg-sra` (default) | same (in our tests) | bare `+` (fg-sra 0.2.1 always writes it bare) |
| `fastq-dump` | same (in our tests) | same (byte-identical decompressed output in our tests) |

With `--engine fg-sra`, chunks converted by the fastq-dump fallback also get a bare `+`,
so a file is uniform. cellranger and other aligners ignore the `+` line; use
`--engine fastq-dump` if you need files that match fasterq-dump's byte for byte (3.4x slower on a 10x run at 2
threads, see [benchmarks.md](benchmarks.md#speed-compared-with-fasterq-dump--gzip)).

**Zero-length reads.** fasterq-dump omits a read of length 0 from its slot file (runs
loaded from FASTQ with a missing mate have them, as do 454 runs). Its files are then *not*
record-for-record in step across slots. srastream follows this (in our tests the files
were equal to fasterq-dump's) and warns with the number of such reads per slot; with
`--require-in-step` it fails instead. fg-sra (0.2.1) would
instead move such spots to an "unpaired" output or drop them, so chunks with zero-length
reads are converted with fastq-dump.

**Technical reads.** Included, in their slot, like `--include-technical`. fg-sra (0.2.1) writes
technical reads to separate outputs numbered by technical read; srastream maps them back
to slots from the layout scan.

**Layouts fg-sra cannot represent** (converted with fastq-dump, per chunk, logged): more
than two or no biological reads per spot, zero-length biological reads, zero-length reads
in a requested technical slot, and read types or read counts that change within a chunk.
A requested slot that never has a non-empty read (e.g. slot 2 of a single-end run) gives a
valid empty gzip file and a warning; a slot beyond the reads per spot is an error.

**Compression.** fg-sra engine: multi-member gzip (BGZF). fastq-dump engine: pigz/zlib
members. Level 1 by default.
