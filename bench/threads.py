#!/usr/bin/env python3
"""How ``srastream dump`` scales with --threads on this machine.

Usage:
    bench/threads.py ARCHIVE WORKDIR [--threads 1,2,4,8,16] [--chunk-spots N]
                     [--slots 1,2] [--engine fg-sra] [--engine-alone] [--cold]

ARCHIVE is a local .sra (or a prefetch directory). WORKDIR receives the outputs of one
run at a time (about the size of the gzipped FASTQ) and is emptied after each run. Run it
on the kind of node the conversions will run on, with as many cores as the largest
thread count (e.g. a whole-node job), and with ``srastream``, ``fg-sra`` and sra-tools on
PATH.

For every thread count it prints wall time, spots/s, the speed-up over the first thread
count, CPU time, peak RSS of the process tree, and the CPU time per stage, sampled from
/proc every 0.2 s:

* ``fg-sra``: the engine (VDB decoding, FASTQ formatting, BGZF compression; scales with
  its threads),
* ``scan``: the ``vdb-dump`` layout scans (one process per 3 threads, run while the
  previous chunk converts),
* ``relay``: srastream's threads that copy the engine's output from the FIFOs to the
  partial files and check its BGZF framing (one thread per requested slot, Python),
* ``other``: srastream's main thread (checks, checkpoints), short-lived helpers.

``--engine-alone`` also times ``fg-sra fastq`` on its own at each thread count (no
chunks, no checks), as the upper bound. ``--cold`` drops the archive from the page cache
before each run (needs root for /proc/sys/vm/drop_caches; otherwise it uses
posix_fadvise, which only drops clean pages of that file).
"""

import argparse
import json
import os
import resource
import shutil
import subprocess
import sys
import threading
import time


def proc_tree(root):
    kids = {}
    for d in os.listdir("/proc"):
        if d.isdigit():
            try:
                with open("/proc/%s/stat" % d, "rb") as f:
                    parts = f.read().rsplit(b")", 1)[1].split()
                kids.setdefault(int(parts[1]), []).append(int(d))
            except OSError:
                pass
    out, stack = [], [root]
    while stack:
        p = stack.pop()
        out.append(p)
        stack.extend(kids.get(p, []))
    return out


TICK = os.sysconf("SC_CLK_TCK")


def stat_cpu(path):
    """(comm, cpu seconds) from a /proc/.../stat file."""
    with open(path, "rb") as f:
        raw = f.read()
    comm = raw[raw.index(b"(") + 1:raw.rindex(b")")].decode(errors="replace")
    fields = raw.rsplit(b")", 1)[1].split()
    return comm, (int(fields[11]) + int(fields[12])) / TICK


def stage_of_process(comm):
    if comm.startswith("fg-sra"):
        return "fg-sra"
    if comm.startswith("vdb-dump"):
        return "scan"
    if comm.startswith("fastq-dump"):
        return "fastq-dump"
    if comm.startswith("pigz"):
        return "pigz"
    return "other"


def stage_of_thread(comm):
    if comm.startswith(("relay-", "pigz-slot")):
        return "relay"
    if comm.startswith("scan"):
        return "scan-py"
    return "other"


class Sampler(threading.Thread):
    """Last seen CPU time per process (children) and per thread (the srastream process)."""

    def __init__(self, root):
        super().__init__(daemon=True)
        self.root = root
        self.procs = {}    # pid -> (stage, cpu)
        self.threads = {}  # tid -> (stage, cpu)
        self.peak_rss = 0
        self.stop = threading.Event()

    def sample(self):
        rss = 0
        for pid in proc_tree(self.root):
            try:
                if pid == self.root:
                    for tid in os.listdir("/proc/%d/task" % pid):
                        comm, cpu = stat_cpu("/proc/%d/task/%s/stat" % (pid, tid))
                        self.threads[int(tid)] = (stage_of_thread(comm), cpu)
                else:
                    comm, cpu = stat_cpu("/proc/%d/stat" % pid)
                    self.procs[pid] = (stage_of_process(comm), cpu)
                with open("/proc/%d/status" % pid) as f:
                    for line in f:
                        if line.startswith("VmRSS:"):
                            rss += int(line.split()[1])
            except (OSError, ValueError):
                pass
        self.peak_rss = max(self.peak_rss, rss)

    def run(self):
        while not self.stop.is_set():
            self.sample()
            time.sleep(0.2)

    def stages(self):
        st = {}
        for stage, cpu in list(self.procs.values()) + list(self.threads.values()):
            st[stage] = st.get(stage, 0.0) + cpu
        return st


def measure(cmd, log):
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.time()
    with open(log, "wb") as lf:
        p = subprocess.Popen(cmd, stdout=lf, stderr=lf)
        s = Sampler(p.pid)
        s.start()
        rc = p.wait()
    s.stop.set()
    s.join()
    wall = time.time() - t0
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    if rc != 0:
        sys.exit("command failed (%d): %s\n%s" % (rc, " ".join(cmd), open(log, errors="replace").read()[-3000:]))
    cpu = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
    return {"wall": wall, "cpu": cpu, "rss_mb": s.peak_rss / 1024, "stages": s.stages()}


def drop_cache(path, cold):
    if not cold:
        subprocess.run(["cat", path], stdout=subprocess.DEVNULL)  # warm: every run reads from memory
        return
    try:
        with open("/proc/sys/vm/drop_caches", "w") as f:
            f.write("1\n")
    except OSError:
        fd = os.open(path, os.O_RDONLY)
        os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        os.close(fd)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive")
    ap.add_argument("workdir")
    ap.add_argument("--threads", default="1,2,4,8,16")
    ap.add_argument("--chunk-spots", type=int, default=None, help="default: srastream's default")
    ap.add_argument("--slots", default=None, help="slots to write (default: all slots of the archive)")
    ap.add_argument("--engine", default="fg-sra", choices=("fg-sra", "fastq-dump"))
    ap.add_argument("--engine-alone", action="store_true", help="also time fg-sra fastq alone")
    ap.add_argument("--cold", action="store_true", help="drop the archive from the page cache before each run")
    ap.add_argument("--repeat", type=int, default=1, help="runs per thread count; the fastest is reported "
                                                          "(default 1; use 3 on a machine shared with other jobs)")
    a = ap.parse_args()

    archive = os.path.abspath(a.archive)
    info = json.loads(subprocess.run(["srastream", "info", archive, "--spots", "10000"], check=True,
                                     capture_output=True).stdout)
    sra = info["path"]
    spots = info["spot_count"]
    slots = [int(s) for s in a.slots.split(",")] if a.slots else list(range(1, info["nslots"] + 1))
    work = os.path.abspath(a.workdir)
    os.makedirs(work, exist_ok=True)
    print("# %s: %d spots, %.2f GB, slots %s, engine %s, chunk %s; %d CPUs available; %s" % (
        info["accession"], spots, info["size"] / 1e9, ",".join(map(str, slots)), a.engine,
        a.chunk_spots or "default", len(os.sched_getaffinity(0)),
        subprocess.run(["srastream", "--version"], capture_output=True, text=True).stdout.strip()), flush=True)
    head = ("| threads | wall s | k spots/s | speed-up | CPU s | fg-sra | scan | relay | other | fastq-dump+pigz "
            "| peak RSS MB |")
    print(head)
    print("|" + "---|" * (head.count("|") - 1), flush=True)
    base = None
    for t in [int(x) for x in a.threads.split(",")]:
        run = os.path.join(work, "run")
        shutil.rmtree(run, ignore_errors=True)
        os.makedirs(run)
        cmd = ["srastream", "dump", archive, "--workdir", os.path.join(run, "staging"), "--threads", str(t),
               "--engine", a.engine]
        if a.chunk_spots:
            cmd += ["--chunk-spots", str(a.chunk_spots)]
        for s in slots:
            cmd += ["--read", "%d=%s/%d.fastq.gz" % (s, run, s)]
        m = None
        for _ in range(max(1, a.repeat)):
            shutil.rmtree(run, ignore_errors=True)
            os.makedirs(run)
            drop_cache(sra, a.cold)
            r = measure(cmd, os.path.join(work, "dump-t%d.log" % t))
            m = r if m is None or r["wall"] < m["wall"] else m
        st = m["stages"]
        base = base or m["wall"]
        known = sum(st.get(k, 0.0) for k in ("fg-sra", "scan", "scan-py", "relay", "fastq-dump", "pigz"))
        print("| %d | %.1f | %.0f | %s | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %.0f |" % (
            t, m["wall"], spots / m["wall"] / 1e3, "%.2f" % (base / m["wall"]), m["cpu"], st.get("fg-sra", 0),
            st.get("scan", 0) + st.get("scan-py", 0), st.get("relay", 0), max(0.0, m["cpu"] - known),
            st.get("fastq-dump", 0) + st.get("pigz", 0), m["rss_mb"]), flush=True)
        shutil.rmtree(run, ignore_errors=True)
    if a.engine_alone:
        print("\nfg-sra fastq alone (whole archive, no chunks, no checks):\n")
        print("| threads | wall s | k spots/s | CPU s | peak RSS MB |\n|---|---|---|---|---|")
        for t in [int(x) for x in a.threads.split(",")]:
            run = os.path.join(work, "run")
            shutil.rmtree(run, ignore_errors=True)
            os.makedirs(run)
            plan = info.get("fg_sra_compatible")
            if not plan:
                print("(layout not convertible by fg-sra alone: %s)" % info.get("fg_sra_incompatible_reason"))
                break
            bio = [s["slot"] for s in info["slots"] if s["type"] == "biological"]
            tech = [s["slot"] for s in info["slots"] if s["type"] == "technical"]
            cmd = ["fg-sra", "fastq", "--offline", "--threads", str(t), "--compression-level", "1"]
            cmd += ["-1", run + "/b1.fq.gz", "-2", run + "/b2.fq.gz"] if len(bio) == 2 else ["-u", run + "/u.fq.gz"]
            for i, _ in enumerate(tech):
                cmd += ["--technical", "%s/t%d.fq.gz" % (run, i)]
            cmd.append(sra)
            m = None
            for _ in range(max(1, a.repeat)):
                shutil.rmtree(run, ignore_errors=True)
                os.makedirs(run)
                drop_cache(sra, a.cold)
                r = measure(cmd, os.path.join(work, "fgsra-t%d.log" % t))
                m = r if m is None or r["wall"] < m["wall"] else m
            print("| %d | %.1f | %.0f | %.1f | %.0f |" % (t, m["wall"], spots / m["wall"] / 1e3, m["cpu"],
                                                        m["rss_mb"]), flush=True)
            shutil.rmtree(run, ignore_errors=True)


if __name__ == "__main__":
    main()
