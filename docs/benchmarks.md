# Benchmarks and validation

* [Validation on real runs](#validation-on-real-runs)
* [Speed compared with fasterq-dump + gzip](#speed-compared-with-fasterq-dump--gzip)
* [Thread scaling](#thread-scaling) - with a recommendation
* [Chunk size](#chunk-size)
* [Checksums](#checksums)
* [fetch](#fetch)

Unless stated otherwise: sra-tools 3.4.1, fg-sra 0.2.1, Python 3.13, a Linux VM with
2 vCPUs, 7 GB RAM and a local SSD, archive in the page cache, `--threads 2`. Peak RSS is
the sum over the process tree (shared libraries counted per process). The scripts are in
[`bench/`](../bench).

## Validation on real runs

Five public runs, downloaded with `prefetch` and with `srastream fetch`, converted with
`fasterq-dump --split-files --include-technical` and with `srastream dump` (both engines),
compared record for record per slot after decompression (fg-sra engine: with the `+` line
of fasterq-dump's output reduced to a bare `+`; fastq-dump engine: byte for byte).

| run | layout (slots) | spots | `.sra` |
|---|---|---|---|
| SRR23997135 | 10x 3': 28 + 90, biological, original read names | 6.12 M | 222 MB |
| SRR24301837 | 10x 5' with index read: I1 8 (technical) + R1 26 (technical) + R2 134 | 6.21 M | 484 MB |
| SRR20076963 | 10x 3': 28 + 91, no read names | 14.18 M | 531 MB |
| SRR2584863 | Illumina 2 × 150 (E. coli genome), original read names | 1.55 M | 302 MB |
| SRR000001 | 454: 4 reads (technical key 4, biological 1-870, technical linker 44, biological 1-528), zero-length reads | 0.47 M | 313 MB |

Results (all runs):

* **fetch**: the `.sra` was byte-identical to prefetch's (md5) in all five, from the AWS
  Open Data location. `kill -9` after the first finished segment(s), rerun: resumed with
  the remaining segments, identical md5. `--source ncbi` is refused for all five with a
  message listing what is available, because NCBI's servers list only the SRA Lite file
  for them; `--source ncbi --allow-lite` downloaded SRR23997135's Lite file, identical to
  what prefetch downloads with SRA Lite preferred. The fall-over of `--source auto` was
  checked against the real servers with an SDL response rewritten so that the AWS
  location returns 404: after 3 attempts per segment it fell over and completed with the
  correct md5.
* **dump, fg-sra engine** (default): every slot identical to fasterq-dump's (apart from
  the bare `+`), including the technical I1/R1 slots of SRR24301837 and the original read
  names. SRR000001 (zero-length reads, technical reads typed between biological ones) was
  converted through the fastq-dump fallback, as intended, and is identical including the
  records fasterq-dump omits.
* **dump, fastq-dump engine**: every slot was byte-identical to fasterq-dump's output in our runs.
* **SRA Lite** (SRR23997135.sralite, constant qualities): both engines identical to
  fasterq-dump on the same file.
* **kill -9 during dump**: with chunks of 1/5 of the run, the whole process group was
  SIGKILLed at random moments and the command rerun until it completed (1-6 kills per
  run over two validation passes, both engines, all five runs): the outputs were
  byte-identical (compressed) to an uninterrupted run with the same chunk size, and their
  records identical to fasterq-dump's.

## Speed compared with fasterq-dump + gzip

SRR23997135 (10x 28 + 90, 6.12 M spots, names kept), `--threads 2`
([`bench/bench.py`](../bench/bench.py)):

| configuration | wall s | CPU s | peak RSS MB | peak disk GB | output GB |
|---|---|---|---|---|---|
| fasterq-dump, then `gzip -1` | 41.5 | 46.7 | 257 | 4.09 | 0.52 |
| fasterq-dump, then `pigz -1 -p 2` | 26.3 | 44.7 | 257 | 4.43 | 0.52 |
| **srastream dump** (fg-sra engine, 1 chunk) | **10.2** | **18.4** | 279 | **0.39** | 0.39 |
| srastream dump, 6 chunks (`--chunk-spots 1000000`) | 13.7 | 23.1 | 355 | 0.39 | 0.39 |
| srastream dump, `--engine fastq-dump` | 34.2 | 56.8 | 142 | 0.52 | 0.52 |
| fg-sra alone (its default deflines, no checks, not restartable) | 5.6 | 10.1 | 156 | 0.29 | 0.29 |

srastream is 4.1x faster than fasterq-dump + `gzip -1` and 2.6x faster than
fasterq-dump + `pigz -p 2`, with ~40 % of the CPU time and a tenth of the peak disk.
Throughput of the fg-sra engine on the real runs (2 threads): 0.6-0.7 M spots/s for the
10x 3' runs (2.6-3 CPU-s per million spots), ~0.36 M spots/s for SRR24301837 (134 bp R2,
three slots; 5 CPU-s per million spots), ~0.2 M spots/s for 2 × 150 bp (8 CPU-s per
million spots).

The fastq-dump engine (`--engine fastq-dump`, and the fallback chunks) is limited by
`fastq-dump` itself, which is single-threaded; only the compression (`pigz`) runs on more
threads. On this 10x run the engine (fastq-dump, pigz and srastream's counting together)
converts 0.18 M spots/s (34.2 s), 3.4x slower than the fg-sra engine; on the validation
runs it converted 0.05-0.18 M spots/s.

## Thread scaling

### What runs in parallel

Within a chunk, fg-sra splits the spots into batches of 16 384 and each of its N worker
threads decodes, formats **and** compresses whole batches; a writer thread per output
puts them in order. Decoding and compression therefore scale together with N.
Around fg-sra, srastream runs (see [design.md](design.md#threads-and-what-runs-concurrently)):

* one relay thread per requested slot (FIFO -> partial file, BGZF framing): light, but
  serial (Python);
* the layout scan of the next chunk while the current one converts: ~20 % of the total
  CPU; one `vdb-dump` per 3 threads, so it keeps up with fg-sra;
* per chunk, between chunks: engine start, per-slot checks, fsync, checkpoint (~0.7 s
  wall);
* the fastq-dump engine (or fallback chunks): `fastq-dump` itself is single-threaded
  (see above); only the compression (`pigz -p N/slots`) uses more threads, so this engine
  stops scaling at ~2-4 threads.

### Measured CPU time per stage

`bench/threads.py`, fastest of 5 runs, default chunk size (one chunk). The test machine
has 2 vCPUs, so only 1 and 2 threads were measured; the CPU time per stage is what
allows the extrapolation to more threads below.

| run | threads | wall s | k spots/s | CPU s | fg-sra | layout scan | relay | other | peak RSS MB |
|---|---|---|---|---|---|---|---|---|---|
| SRR20076963 (28 + 91, 14.2 M spots) | 1 | 29.2 | 485 | 36.1 | 27.8 | 6.5 | 0.8 | 1.0 | 319 |
| | 2 | 20.2 | 700 | 37.7 | 29.1 | 7.0 | 0.8 | 0.8 | 359 |
| SRR23997135 (28 + 90, 6.1 M spots, names) | 1 | 15.1 | 405 | 18.2 | 13.8 | 3.1 | 0.3 | 0.9 | 239 |
| | 2 | 9.9 | 617 | 18.1 | 13.8 | 3.2 | 0.3 | 0.8 | 284 |

fg-sra alone on SRR20076963: 28.9 s with 1 thread, 14.5 s with 2 (2.0x); its four worker
threads at `--threads 4` each used 6.7-7.1 CPU-s, its main and writer threads together
0.5 s (~2 % of its CPU). With 1 thread, srastream already uses both vCPUs (fg-sra on one,
the layout scan on the other); with 2 threads the machine is saturated (CPU time / wall
time = 1.9), so 20.2 s is close to the 2-core limit of 37.7 CPU-s / 2 = 18.9 s.

Per million spots of a 10x 3' run (28 + 91, no names), in CPU seconds:

| stage | CPU s per M spots | runs on | serial? |
|---|---|---|---|
| fg-sra (decode, format, compress) | 2.0 | N threads | ~2 % (its main/writer threads) |
| layout scan | 0.48 | ceil(N/3) processes, overlapped with fg-sra | no |
| relay (2 slots) | 0.06 | 1 thread per slot, overlapped | yes (Python), caps at ~15 M spots/s |
| other: start-up, per-chunk checks and checkpoint | 0.06 | main thread, between chunks | yes |
| **total** | **2.6** | | serial part ~3 % |

### Extrapolation and recommendation (not measured beyond 2 cores)

With these numbers the conversion is CPU-bound and almost entirely parallel, so on N
cores it should run at roughly N / 2.6 µs ≈ 0.38 M spots/s per thread (10x 3' without
names; ~0.33 with names; runs with longer reads proportionally fewer), until the
storage becomes the limit: per million spots of such a run, srastream reads ~37 MB of the
archive and writes ~71 MB of fastq.gz.

| threads | expected spots/s | read + write MB/s | a large public 10x run (SRR29685223, 885 M spots) |
|---|---|---|---|
| 4 | ~1.5 M | ~55 + 105 | ~10 min |
| 8 | ~3 M | ~110 + 215 | ~5 min |
| 16 | ~6 M | ~220 + 430 | ~2.5 min (if the storage keeps up) |

**Recommendation: `--threads 8`** (and 8 cores, 2 GB of memory for the job). 4 threads if
cores are scarce; 16 only on fast local or parallel storage. Beyond that the storage, not
srastream, is likely to be the limit. Peak RSS grows with the threads; measured on the
2-vCPU machine with the threads oversubscribed (SRR23997135, summed over the process
tree): 0.28 GB at 2, 0.63 GB at 8, 1.07 GB at 16 threads. With the fastq-dump engine
(output byte-identical in our tests), use 4 threads: `fastq-dump` itself is single-threaded.

**Caveat:** the scaling beyond 2 threads is extrapolated from the CPU time per stage, not
measured: fg-sra's parallel efficiency at 8-16 threads, the memory bandwidth and the
storage of a given node decide. `bench/threads.py` measures it on your own nodes:

```bash
bench/threads.py sra/SRR20076963 /scratch/$USER/bench --threads 1,2,4,8,16 --engine-alone
```

It prints wall time, spots/s, speed-up, CPU time per stage (fg-sra, layout scan, relay,
other) and peak RSS per thread count, and with `--engine-alone` the same for fg-sra
without srastream; `--cold` drops the archive from the page cache before each run.

## Chunk size

Each chunk costs ~0.7 s of wall time and ~0.9 s of CPU (engine and scan start-up, reading
the first and last records of each slot, fsync, checkpoint): 6 chunks instead of 1 on
SRR23997135 took 13.7 s instead of 10.2 s. With the default of 50 M spots a 900 M-spot run
has 18 chunks (~15 s in total), and after a crash the rerun repeats at most the chunk in
flight (~3.5 GB of fastq.gz for a 10x 3' run).

## Checksums

Every chunk's bytes are hashed (CRC-32) while they are written, and before the hand-over
the output is read once and compared (see [design.md](design.md#overview)); the chunks
are checked by up to `--threads` threads. The cost depends on the zlib that Python uses
(`python -c "import zlib; print(zlib.ZLIB_RUNTIME_VERSION)"`): zlib-ng hashes at ~13 GB/s
per core, zlib 1.3.1 at ~0.75 GB/s. Two runs each without and with the checksums, the
output dropped from the page cache before it is checked:

| archive (output) | Python, zlib | final check | srastream CPU | wall time without -> with |
|---|---|---|---|---|
| SRR23997135, 1 chunk, `--require-in-step` (392 MB) | 3.13, zlib-ng | 0.2 s (2.1-2.4 GB/s) | +0.1 s | 10.0 -> 10.3 s |
| same | 3.9, zlib 1.3.1 | 0.4 s (0.9 GB/s) | +1.0 s | 10.4 -> 10.9 s |
| synthetic 4 M spots, 4 chunks (466 MB) | 3.13, zlib-ng | 0.2 s (2.2 GB/s) | +0.2 s | 11.3 -> 11.2 s |
| same | 3.9, zlib 1.3.1 | 0.4 s (1.1 GB/s) | +1.2 s | 11.0 -> 11.7 s |

So 0-6 % at 2 threads (differences below ~0.3 s are within the noise of these runs). For a 900 M-spot 10x run (~64 GB of output) the final check
reads 64 GB: about a minute at 1 GB/s, longer where the storage is slower.

A resume that has to continue in checked copies of the partial files (a holder on another
host that may still be running, see [design.md](design.md#locking)) copied and checked
2.6 GB in 3.6 s (0.7 GB/s, page cache dropped before); at 200 MB/s of shared storage the
64 GB of a large run take about 5-6 min. Every other resume renames the partial files instead,
which added ~0.3 ms to its checkpoint write (median of 20, local disk).

## fetch

Download of the normalized `.sra` from the AWS Open Data location with the default 8
connections, md5 check included, against `prefetch` on the same machine and
network (both md5-identical); absolute numbers depend on the network:

| run | size | prefetch | srastream fetch |
|---|---|---|---|
| SRR23997135 | 222 MB | 6.0 s | 3.1 s |
| SRR24301837 | 484 MB | 13.1 s | 6.0 s |
| SRR20076963 | 531 MB | 13.7 s | 3.9 s |
| SRR2584863 | 302 MB | 7.7 s | 2.7 s |
| SRR000001 | 313 MB | 7.4 s | 3.1 s |

With throttled connections (local test server, 8 connections limited to 5 MB/s each,
[`bench/fetch_bench.py`](../bench/fetch_bench.py), 256 MiB) the throughput is 30-31 MB/s
of the ideal 40 MB/s; the local test server itself (Python) takes part of the 2 vCPUs.
