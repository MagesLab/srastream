#!/usr/bin/env python3
"""Throughput of ``srastream fetch`` against the local Range server of the tests, with
each connection throttled (like a per-connection limit of a remote server).

Usage: fetch_bench.py WORKDIR [--mb 256] [--connections 8] [--per-conn-mbps 5]

Prints the wall time and throughput of one download (md5 verification included) and the
ideal throughput (connections x per-connection limit).
"""

import argparse
import hashlib
import os
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tests"))
from rangeserver import RangeServer  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("--mb", type=int, default=256)
    ap.add_argument("--connections", type=int, default=8)
    ap.add_argument("--per-conn-mbps", type=float, default=5.0)
    ap.add_argument("--segment-mb", type=int, default=16)
    a = ap.parse_args()
    data = random.Random(1).randbytes(a.mb << 20)
    s = RangeServer()
    s.files["blob"] = data
    s.faults["slow"] = (64 << 10) / (a.per_conn_mbps * 1e6)  # seconds per 64 KiB sent
    out = Path(a.workdir).absolute() / "fetch_bench"
    shutil.rmtree(out, ignore_errors=True)
    env = dict(os.environ, SRASTREAM_SEGMENT_BYTES=str(a.segment_mb << 20), NO_PROXY="127.0.0.1,localhost",
               no_proxy="127.0.0.1,localhost")
    t0 = time.time()
    p = subprocess.run([sys.executable, "-m", "srastream", "fetch", "SRR1", "--outdir", str(out), "--connections",
                        str(a.connections), "--url", s.url + "/blob", "--md5", hashlib.md5(data).hexdigest()],
                       env=env, stderr=subprocess.PIPE, text=True)
    dt = time.time() - t0
    s.close()
    if p.returncode != 0:
        sys.exit(p.stderr)
    assert (out / "SRR1" / "SRR1.sra").read_bytes() == data
    shutil.rmtree(out)
    print("%d MiB, %d connections throttled to %.1f MB/s each: %.1f s, %.1f MB/s (ideal %.1f MB/s)" % (
        a.mb, a.connections, a.per_conn_mbps, dt, len(data) / dt / 1e6, a.connections * a.per_conn_mbps))


if __name__ == "__main__":
    main()
