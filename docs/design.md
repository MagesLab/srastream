# Design

How `srastream dump` converts, checks and checkpoints, and what it is designed to do. For the
command line see [usage.md](usage.md).

## Overview

`dump` converts the archive in chunks of spots (default 50 M spots). Per chunk:

1. **Layout scan.** `vdb-dump -C READ_LEN,READ_TYPE` (two small columns, ~0.5 µs of CPU
   per spot) gives the expected number of records and bases per slot, which reads are
   empty and how they are typed. The scan of the next chunk runs while the current one
   converts, split over one `vdb-dump` per 3 threads.
2. **Engine.** By default [fg-sra](https://github.com/fg-labs/fg-sra) (`fg-sra fastq
   --min-spot-id/--max-spot-id`, NCBI's own VDB decoder, multi-threaded BGZF) writes the
   chunk into one named pipe (FIFO) per requested slot. srastream appends the bytes to
   per-slot partial files in the staging directory: each chunk adds gzip members, no
   intermediate file is written. fg-sra writes pairs and single reads, so a chunk whose
   layout fg-sra does not write the way fasterq-dump does (zero-length reads, more than two
   biological reads, changing read types; see [usage.md](usage.md#output-format-and-parity-with-fasterq-dump))
   is converted with **`fastq-dump -N/-X --split-files`** instead, again through FIFOs,
   compressed by `pigz` (or zlib). Both engines get explicit local paths and a private
   sra-tools configuration with remote access and cloud probing disabled, so that `dump`
   does not touch the network.
3. **Checks** (below). A chunk failing a check is discarded and redone with fastq-dump; a
   fastq-dump chunk failing its counts fails the run.
4. **Checkpoint.** The partial files are fsynced, then `state.json` (spot position, byte
   size of every partial, the CRC-32 of the bytes each slot got in this chunk, running
   totals) is replaced atomically (write tmp, fsync, rename, fsync directory). After a
   crash, the partials are truncated to the sizes in the checkpoint and the conversion
   continues with the next spot: by design the rerun repeats at most the chunk in flight.
   A resumed run checks the partials' sizes, not their content (reading them at every
   restart would cost a full read of the output each time); the content is checked once,
   before the hand-over.

After the last chunk:

5. **Verification.** All spots converted and covered by the layout scans; partial sizes
   match the checkpoint; the per-chunk results of every slot add up to the records and
   bases the layout scans found there (for fastq-dump chunks these are the counts taken
   from the stream; for fg-sra chunks they are the layout scan's, accepted after the
   per-chunk checks below, so for them this sum is bookkeeping, not a further check);
   with `--require-in-step`, all requested slots have the same number of records (if
   not, the output is kept and a rerun without the option places it); the archive's
   stored spot and base counts (`sra-stat --quick`) equal what its reads contain; and,
   when all of that passed, every partial file is read once and each chunk's bytes are
   compared with the CRC-32 recorded when they were written (this catches bytes changed
   afterwards, by the storage or by another process; it costs one sequential read of the
   output, see [benchmarks.md](benchmarks.md)). Two kinds of failure:
   * the stored counts disagree with the reads: a property of the archive, which
     converting again does not change. The output stays in STAGING, the run exits 1, a
     rerun fails again in seconds, and `--accept-metadata-mismatch` accepts it;
   * anything else: resuming cannot help (the checkpoint covers the whole archive), so the
     progress is discarded (the checkpoint first, so that a kill in between leaves a
     STAGING that is converted again) and the failure recorded with its checkpoint in
     `<STAGING>.failed-state.json` next to STAGING (outside the directory that is wiped).
     The next run converts from scratch; if it fails with the same problems, the runs
     after it stop at once instead of converting for hours again (delete the file to try
     once more). A successful run removes the file.
6. **Hand-over.** Each partial is hard-linked (or, across file systems, copied and
   fsynced) to a hidden temporary name next to DEST and renamed onto DEST; each DEST
   placed is recorded in the checkpoint (size, inode, mtime), so a resumed hand-over does
   not copy it again. The staging directory is deleted only after all DESTs are in place:
   the partials first, then the checkpoint, the marker and the lock, so a kill during the
   hand-over (or a workflow engine deleting a failed job's DESTs) is meant to be recovered
   by a rerun; a STAGING left with only the lock file(s) is accepted by the next run. Whether
   every DEST can be written (directory creatable, a file creatable there, DEST not a
   directory, not the archive, not inside STAGING, no two slots on the same file by real
   path) is checked before the conversion starts.

STAGING layout:

```
STAGING/.srastream-staging            marker: this directory belongs to srastream
STAGING/.lock, .lock.owner            flock and owner file: one process per STAGING (see Locking)
STAGING/state.json                    checkpoint
STAGING/srastream-offline.mkfg        sra-tools settings: no remote access, no cloud probing
STAGING/slot_<N>.<G>.fastq.gz.partial gzip members appended per chunk (G: generation, see Locking)
STAGING/run.<G>/                      FIFOs and engine log of the chunk in flight
```

## Checks per chunk

**fastq-dump chunks:** the records and bases of every slot are counted in the
(uncompressed) stream and must match the layout scan.

**fg-sra chunks:** inflating all output to count it would cost ~50 % more CPU, so these
checks are made instead:

* fg-sra's metrics match the layout scan: spots converted, pairs/single/technical reads
  written, biological and technical bases, nothing dropped or unrouted;
* every slot's output is complete BGZF: gzip members with a BGZF size field, nothing after
  the last complete block, an end-of-file block at the end;
* the uncompressed size of every slot's output (sum of the BGZF block trailers, no
  inflating) equals what the layout scan predicts for the slot from its records, bases
  and read lengths (a record is `@<acc>.<spot> <name> length=<len>`, sequence, `+`,
  quality) plus the read names: without original names (fg-sra's metrics), the names are
  the spot ids and the size must match exactly; with original names, the name bytes left
  over must be the same for every requested slot;
* the first and the last record of every slot (inflated from the partial file) equal the
  archive's records of the chunk's first and last spot: name, length, sequence and
  quality from `vdb-dump`.

Together these are meant to catch swapped or misrouted outputs (also of equal read lengths), truncated
outputs, wrong spot ranges, and missing or extra records in a slot whose size the layout
predicts (exactly without original names; with names, unless all requested slots are off
by the same name bytes, or only one slot is requested). A record whose bases are altered
in place without changing lengths would not be noticed by them. The checks cost ~0.2 s of
CPU per chunk.

## Child processes

Only the srastream process writes the partial files (children write into pipes), so that an
orphaned process is not expected to append to a partial behind the next run's back.
Children are also meant not to be left running:

* bioconda's `vdb-dump` and `fastq-dump` are a driver (`sratools`) that forks the real
  program (`vdb-dump-orig`, `fastq-dump-orig`) and waits for it, without passing signals
  on or setting a death signal. So every child (engine, `pigz`, layout scans) runs in a
  **process group of its own**, led by a tiny supervisor (`python -I -S -c`, started with
  `setsid`; ~20 ms per child). The supervisor sets `PR_SET_PDEATHSIG`, so the kernel
  signals it when srastream dies, even by SIGKILL; it then SIGKILLs its whole group. It
  also checks that srastream did not die before the signal was set, passes SIGTERM on
  to the group, exits like the program (same status, or the same signal), and kills
  whatever is left in the group when the program ends. The program starts with the
  default actions for SIGPIPE and SIGXFSZ. A program killed by a signal is reported with
  that signal (SIGKILL, which srastream itself never sends first, is usually an
  out-of-memory killer); if the out-of-memory counter of srastream's memory cgroup (where
  a batch system confines the job) went up while the chunk ran, the message says so -
  also when a driver program hides how its child ended. If the supervisor itself is
  killed, srastream kills the rest of its group as soon as it notices.
* srastream signals process groups, not processes: on an error, on SIGTERM/SIGINT and at
  exit, every child still running (also those of the layout-scan threads) gets SIGTERM
  and, after a grace period, SIGKILL.
* While the fastq-dump engine runs, the compressors are watched as well as the engine:
  if `pigz` exits early or its output cannot be written (full file system, quota, I/O
  error), pigz and the engine are killed and the run fails at once, instead of the relay
  blocking on pigz's input and fastq-dump on its FIFO. Relay threads are joined with a
  time limit, also after a normal end of the engine.

The supervisor is started without `preexec_fn`, which can deadlock in a multi-threaded
process. The stderr of every child is read concurrently (or goes to a log file), so that a
chatty child does not block on a full pipe. The tests check that no descendant survives a
SIGKILL or SIGTERM of srastream at engine start, in the middle of a chunk and during a
layout scan, with the real bioconda programs and with a driver whose child keeps running.

srastream's threads carry kernel names (`relay-slot1`, `scan`, `scan-part0`, ...), so
`top -H` or `/proc/PID/task/*/comm` show where its CPU time goes. At the end, `dump` logs
the CPU time of the child processes and of srastream itself.

## Threads and what runs concurrently

| what | threads / processes | scales with `--threads` |
|---|---|---|
| fg-sra: VDB decoding, FASTQ formatting, BGZF compression of 16 384-spot batches | N workers + 1 writer per output | yes |
| relay: FIFO -> partial file, BGZF framing, page-cache bounding | 1 Python thread per requested slot | no |
| layout scan of the next chunk (`vdb-dump` + line counting) | ceil(N/3) processes | yes (by splitting the range) |
| per-chunk checks, fsync, checkpoint, engine start | main thread | no (~0.7 s per chunk) |
| fastq-dump engine / fallback chunks | 1 `fastq-dump` + per slot 1 `pigz -p N/slots` and 1 Python counting thread | compression only |

The relay threads release Python's GIL while they read and write, but the BGZF parsing
holds it, so their CPU time is effectively serial; it is the main part that does not
scale. The FIFOs are enlarged to 1 MiB (`F_SETPIPE_SZ`) to keep the relay's per-read
overhead down. See [benchmarks.md](benchmarks.md#thread-scaling) for measured numbers.

## Locking

One process per STAGING. The lock has two parts, and a run needs both:

* `flock` on `STAGING/.lock`: a second srastream waits up to 10 s (`SRASTREAM_LOCK_WAIT`)
  and then fails with exit status 75. Other lock errors are reported as such. On file
  systems without working `flock` (Lustre mounted without `flock`, NFS without lock daemon:
  ENOLCK/ENOSYS/EOPNOTSUPP) srastream logs that and relies on the second part alone.
* The owner file `STAGING/.lock.owner`. On some mounts `flock` succeeds but is node-local
  (Lustre `localflock`, NFS v2/v3 with `nolock` or `local_lock=flock` or `all`): it keeps
  runs on the same node apart, but not runs on different nodes, and srastream cannot tell;
  a cluster-wide `flock` can also be lost unnoticed (e.g. an NFSv4 lease that expired while
  the node was cut off). The owner file keeps runs on different nodes apart there, and runs
  with and without a working `flock` apart from each other:
  * It holds pid, host, boot id, PID namespace, process start time, kind of lock and a
    random token, and is created complete or not at all: written to a file of its own,
    then hard-linked to the name (which fails if the name exists).
  * Its holder refreshes it every 5 s (`SRASTREAM_LOCK_HEARTBEAT`) and checks each time,
    and before every checkpoint, that it still holds its token.
  * It is stale if its holder ran on this host, in this boot and in the same PID
    namespace, and that process is gone; for any other holder (another host, or a
    container with a PID namespace of its own, e.g. `apptainer --containall`, whose pids
    mean nothing here), if the file has not changed for 60 s (`SRASTREAM_LOCK_STALE`) of
    the waiter's own observation, or for two heartbeats while its time stamp is older than
    60 s (so clock differences between hosts do not matter). A waiter whose own wait (10 s)
    would end earlier waits until it can tell (at most ~70 s): a retry on another node right
    after a node failure or SIGKILL is meant to succeed without breaking the lock of a live
    holder.
  * A stale file is moved away and checked: if it is not the one judged stale (another
    waiter broke that and took the lock meanwhile), it is given back.
  * A holder whose file was removed or replaced (it was suspended, or its file system hung,
    for longer than 60 s, and another process took over) stops with exit status 75 once it
    notices (at its next heartbeat or lock check): its writers refuse to write, its
    children are killed, and it does not write the checkpoint (the lock is checked once
    more right before the rename, and its temporary file is its own). Writes already in
    flight when it wakes up can still complete, so the new holder does not rely on that.

`fetch` locks `DIR/ACCESSION/.srastream-fetch.lock` (and `.srastream-fetch.lock.owner`)
the same way.

**Generations.** A run writes, checks and hands over only partial files named after its
own lock token (generation `G`). The checkpoint names its holder (process, host identity,
kind of lock) and whether it released STAGING (it does so at exit, once its partial files
are closed). A run that resumes a checkpoint

* renames its partial files to its own generation if nothing else can write into them any
  more: their holder released STAGING, completed the conversion (after that its files are
  only handed over), or ran on this host (same boot and PID namespace) and is gone. The
  checkpoint names the new generation (and the old file names) before the first rename,
  so a run killed in between leaves files the next run finds. A rename is atomic: if two
  runs took over the same checkpoint at once (which the lock is meant to prevent), only
  one gets each file, and the other stops with exit status 75;
* otherwise (the holder may still be running: it ran on another host or in another PID
  namespace, with `flock` or without) first copies the checkpointed part of every partial
  file into new files, checks the copies against the recorded checksums, records the new
  generation in the checkpoint and removes the old files. Whatever the old holder still
  writes then goes into files nobody uses. The copy is logged with its size and time; it
  needs free space for the partial files once more, which is checked before it starts.
  This copy is made only when a run on another host (or PID namespace) is resumed after a
  SIGKILL, a node failure or a lock take-over; a run stopped by SIGTERM, a run killed on
  the same host and a complete conversion are resumed without copying;
* removes the partial and temporary checkpoint files of other generations (copies of a
  run killed during its take-over, files of a holder whose lock was taken over).

So two runs that do write into the same STAGING at once (a holder suspended for longer
than 60 s, or a lock that failed in both parts) are designed not to continue the same
files, and a run hands over only files of its own generation, which no other run writes;
the checksums checked before the hand-over are meant to make a run fail rather than hand
over bytes that changed behind its back. Still, one job at a time per STAGING (e.g. one
job per accession in the workflow) is the intended use.

## Page cache

Many batch schedulers (e.g. Slurm with cgroup memory enforcement) charge the page cache
of what a job reads and writes to the job's memory, and dirty pages cannot be reclaimed
until the file system has taken them, so a job streaming tens of GB can be killed although
its processes hold a few hundred MB. srastream therefore:

* starts the write-back of each partial file every 64 MiB and waits for and drops the
  window before it (`sync_file_range` + `POSIX_FADV_DONTNEED`; at most ~128 MiB of cached
  output per slot); fsyncs and drops the partials at each checkpoint;
* drops the archive's pages after each chunk (the whole file: spot ranges do not map to
  byte ranges in the columnar archive);
* bounds the cross-file-system copy of the hand-over the same way;
* in `fetch`, drops each segment after its `fdatasync` and the file during the md5 pass.

With this, a memory request of a few GB was enough in our tests; it should not grow with
the archive size.

## Design goals

These describe what the design aims for and what was tested; they are not promises
(see the README for the no-warranty note).

* A `kill -9` at any moment (inside the engine, between the data fsync and the
  checkpoint, during the checkpoint write, during the hand-over or the cleanup) is
  designed to leave a state from which the rerun produces the same output as an
  uninterrupted run with the same chunk size. In our tests (at named points and at random
  moments, on synthetic and real archives) the output was byte-identical.
* Disk: designed to need no uncompressed or intermediate files; the partial outputs become
  the DESTs by hard link, so peak disk use is the size of the output. Twice that while
  copying: at the hand-over, on DEST's file system, if STAGING and DEST are on different
  file systems; and in STAGING when a resume copies the partial files of a holder that may
  still be running (see [Locking](#locking)) - in the worst case, a take-over shortly
  before the end, about twice the output plus the old holder's chunk in flight (a removed
  file that a process still has open frees its space only when that process exits). The
  archive itself is needed locally (`prefetch` or `srastream fetch`).
* Memory (at 2 threads): srastream itself ~50 MB; fg-sra ~170-250 MB (bounded buffers;
  0.2.1 reads the archive with `pread` rather than `mmap`, so its memory does not grow
  with the archive); each layout scan ~70 MB, independent of the read lengths (the scan
  is folded into running totals block by block). The whole process tree: ~0.3 GB at 2,
  ~0.6 GB at 8, ~1.1 GB at 16 threads (measured on 2 cores).
* Durability assumes a file system with working `fsync` and atomic `rename` (local file
  systems, NFS, Lustre, GPFS). Without `flock`, or with a `flock` that works only within
  a node, the owner file with its heartbeat keeps runs apart (see [Locking](#locking)).
* Errors are reported as one line on stderr (with a hint for file-system errors such as
  permissions, a full disk or a path that is not a directory) and exit status 1 (75 for
  a lock held by another process; see [usage.md](usage.md#exit-status)).

## Limitations

* What the per-chunk checks of fg-sra output do not cover: see above.
* A failed checksum in the final check discards the whole conversion, not only the chunks
  after the last good one (the checkpoint keeps running totals per slot, not per chunk).
* Aligned (cSRA) archives, PacBio/Nanopore runs and archives that need reference
  sequences from outside the file have not been tested; `dump` reads only the SEQUENCE
  table layout.
* The fastq-dump engine runs `fastq-dump` single-threaded (0.05-0.18 M spots/s on the
  validation runs, 3.4x slower than the fg-sra engine on a 10x run; see
  [benchmarks.md](benchmarks.md#speed-compared-with-fasterq-dump--gzip)); a chunk with a
  single zero-length read is converted entirely by fastq-dump.
* Linux only (FIFOs, `poll`, `prctl`, `posix_fadvise`).

## Why chunks of released converters

Streaming converters such as fg-sra and sracha remove fasterq-dump's intermediates, but a
conversion that is interrupted starts again from the beginning. Forking ncbi-vdb (~2 M
lines of C) or a converter to add resumability would mean maintaining a decoder; driving
released converters by spot range from a small checkpointing layer gets the same
restartability with their decoders, their speed and their updates. sracha (0.10.1) maps
the archive into memory (`mmap`), so its resident memory and page cache grow with the
archive in a memory-limited job; fg-sra (0.2.1) reads with `pread`, which is why it is
the default engine.
