#!/usr/bin/env python3
"""Benchmark srastream against fasterq-dump + gzip on a local archive.

Usage: bench.py ARCHIVE.sra WORKDIR [--threads N] [--chunks 4000000,1000000,...] [--skip-baseline]

For each configuration: wall time, CPU time (user+sys of all children), peak summed RSS
of the process tree (what a job's memory cgroup sees, page cache excluded) and peak
extra disk use in WORKDIR (outputs + temporaries), sampled every 0.1 s.
"""

import argparse
import os
import resource
import shutil
import subprocess
import sys
import threading
import time


def tree_rss_kb(root_pid):
    kids = {}
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open("/proc/%s/stat" % d) as f:
                parts = f.read().rsplit(")", 1)[1].split()
            kids.setdefault(int(parts[1]), []).append(int(d))
        except OSError:
            continue
    total, stack = 0, [root_pid]
    while stack:
        pid = stack.pop()
        try:
            with open("/proc/%d/status" % pid) as f:
                for line in f:
                    if line.startswith("VmRSS:"):
                        total += int(line.split()[1])
        except OSError:
            pass
        stack.extend(kids.get(pid, []))
    return total


def disk_bytes(path):
    total = 0
    for root, dirs, files in os.walk(path):
        for name in files:
            try:
                total += os.lstat(os.path.join(root, name)).st_blocks * 512
            except OSError:
                pass
    return total


def measure(cmds, workdir):
    """Run shell commands one after another; returns dict of measurements."""
    peak = {"rss": 0, "disk": 0}
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.time()
    for cmd in cmds:
        p = subprocess.Popen(cmd, shell=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        stop = threading.Event()

        def sample():
            while not stop.is_set():
                peak["rss"] = max(peak["rss"], tree_rss_kb(p.pid))
                peak["disk"] = max(peak["disk"], disk_bytes(workdir))
                time.sleep(0.1)
        th = threading.Thread(target=sample, daemon=True)
        th.start()
        err = p.stderr.read()
        rc = p.wait()
        stop.set()
        th.join()
        if rc != 0:
            sys.exit("command failed (%d): %s\n%s" % (rc, cmd, err.decode()[-2000:]))
    wall = time.time() - t0
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
    out = disk_bytes(os.path.join(workdir, "out"))
    return {"wall": wall, "cpu": cpu, "rss_mb": peak["rss"] / 1024, "peak_disk_gb": peak["disk"] / 1e9,
            "out_gb": out / 1e9}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive")
    ap.add_argument("workdir")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--chunks", default="4000000,1000000,500000,250000")
    ap.add_argument("--skip-baseline", action="store_true")
    ap.add_argument("--fastq-dump-chunk", type=int, default=1000000)
    a = ap.parse_args()
    sra = os.path.abspath(a.archive)
    acc = os.path.basename(sra).rsplit(".", 1)[0]
    t = a.threads
    configs = []
    if not a.skip_baseline:
        configs.append(("fasterq-dump + gzip -1 (sequential)", [
            "fasterq-dump --split-files --include-technical -e {t} -O {w}/out -t {w}/tmp {sra}",
            "gzip -1 {w}/out/{acc}_1.fastq", "gzip -1 {w}/out/{acc}_2.fastq"]))
        configs.append(("fasterq-dump + pigz -1 -p {t}", [
            "fasterq-dump --split-files --include-technical -e {t} -O {w}/out -t {w}/tmp {sra}",
            "pigz -1 -p {t} {w}/out/{acc}_1.fastq {w}/out/{acc}_2.fastq"]))
        configs.append(("fg-sra fastq alone (not restartable)", [
            "mkdir -p {w}/out && fg-sra fastq --offline -t {t} {sra} -1 {w}/out/R1.fq.gz -2 {w}/out/R2.fq.gz"]))
    for c in a.chunks.split(","):
        configs.append(("srastream dump, fg-sra, --chunk-spots %s" % c, [
            "srastream dump {sra} --workdir {w}/staging --threads {t} --chunk-spots %s "
            "--read 1={w}/out/R1.fq.gz --read 2={w}/out/R2.fq.gz" % c]))
    configs.append(("srastream dump, --engine fastq-dump, --chunk-spots %d" % a.fastq_dump_chunk, [
        "srastream dump {sra} --workdir {w}/staging --threads {t} --engine fastq-dump --chunk-spots %d "
        "--read 1={w}/out/R1.fq.gz --read 2={w}/out/R2.fq.gz" % a.fastq_dump_chunk]))
    print("| configuration | wall s | CPU s | peak RSS (process tree) MB | peak disk GB | output GB |")
    print("|---|---|---|---|---|---|")
    for name, cmds in configs:
        w = os.path.abspath(os.path.join(a.workdir, "run"))
        if os.path.exists(w):
            shutil.rmtree(w)
        os.makedirs(w)
        subprocess.run("cat %s > /dev/null" % sra, shell=True)  # warm page cache, as for every run
        m = measure([c.format(t=t, w=w, sra=sra, acc=acc) for c in cmds], w)
        print("| %s | %.1f | %.1f | %.0f | %.2f | %.2f |" % (name.format(t=t), m["wall"], m["cpu"], m["rss_mb"],
                                                           m["peak_disk_gb"], m["out_gb"]), flush=True)
        shutil.rmtree(w)


if __name__ == "__main__":
    main()
