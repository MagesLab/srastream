"""Command line interface."""

from __future__ import annotations

import argparse
import os
import signal
import sys

from . import __version__
from . import util
from .util import Locked, SrastreamError, UsageError, describe_oserror, log, setup_logging, terminate_all


def _int(s, what="an integer"):
    try:
        return int(str(s).replace("_", ""))
    except ValueError:
        raise argparse.ArgumentTypeError("expected %s, got %r" % (what, s))


def _positive_int(s):
    v = _int(s, "a positive integer")
    if v < 1:
        raise argparse.ArgumentTypeError("must be a positive integer, got %r" % s)
    return v


def _nonnegative_int(s):
    v = _int(s, "an integer >= 0")
    if v < 0:
        raise argparse.ArgumentTypeError("must not be negative, got %r" % s)
    return v


def _level(s):
    v = _int(s, "a gzip level 1-9")
    if not 1 <= v <= 9:
        raise argparse.ArgumentTypeError("must be 1-9, got %r" % s)
    return v


def _rate(s):
    """Bytes per second, with an optional k/M/G suffix (powers of 1000)."""
    t = str(s).strip().lower()
    t = t[:-2] if t.endswith("/s") else t
    t = t[:-1] if t.endswith("b") else t
    mult = 1
    if t and t[-1] in "kmg":
        mult = {"k": 10 ** 3, "m": 10 ** 6, "g": 10 ** 9}[t[-1]]
        t = t[:-1]
    try:
        v = float(t) * mult
    except ValueError:
        raise argparse.ArgumentTypeError("expected bytes per second, e.g. 100000 or 100k, got %r" % s)
    if v < 0:
        raise argparse.ArgumentTypeError("must not be negative")
    return v


def _seconds(s):
    try:
        v = float(s)
    except ValueError:
        raise argparse.ArgumentTypeError("expected seconds, got %r" % s)
    if v <= 0:
        raise argparse.ArgumentTypeError("must be positive")
    return v


EPILOG = ("Exit status: 0 success; 1 error (message on stderr); 2 invalid command line; 75 another srastream "
          "process holds the lock on the directory (or took it over), retry later; 128+N stopped by signal N "
          "(e.g. 143 for SIGTERM); rerun to resume from the last checkpoint.")


def build_parser():
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("-v", "--verbose", action="store_true", default=argparse.SUPPRESS, help="debug logging")
    p = argparse.ArgumentParser(
        prog="srastream", parents=[common], epilog=EPILOG,
        description="Restartable, checked conversion of SRA archives to per-read fastq.gz files "
                    "(fasterq-dump --split-files --include-technical numbering), and resumable downloads.")
    p.add_argument("--version", action="version", version="srastream " + __version__)
    sub = p.add_subparsers(dest="command", metavar="COMMAND")
    sub.required = True

    d = sub.add_parser("dump", parents=[common], epilog=EPILOG,
                       help="convert a local .sra to per-slot fastq.gz files, restartably",
                       description="Convert a local .sra/.sralite (or a prefetch directory holding one) to one "
                                   "gzipped FASTQ per requested read slot. Progress lives in --workdir; rerun the "
                                   "same command to resume after an interruption.")
    d.add_argument("sra", metavar="SRA_PATH", help=".sra/.sralite file, or prefetch output directory with exactly one")
    d.add_argument("--workdir", required=True, metavar="STAGING",
                   help="staging directory for partial outputs and the checkpoint (removed on success)")
    d.add_argument("--read", action="append", required=True, metavar="SLOT=DEST", dest="reads",
                   help="write read slot SLOT (1-based, as in fasterq-dump --split-files --include-technical "
                        "<acc>_<SLOT>.fastq) to DEST (gzip); repeatable")
    d.add_argument("--threads", type=_positive_int, default=None, metavar="N",
                   help="threads for the engine and compression (default: CPUs available to the process)")
    d.add_argument("--chunk-spots", type=_positive_int, default=50_000_000, metavar="N",
                   help="spots per checkpointed chunk (default 50000000)")
    d.add_argument("--level", type=_level, default=1, metavar="L", help="gzip level 1-9 (default 1)")
    d.add_argument("--engine", choices=("fg-sra", "fastq-dump"), default="fg-sra",
                   help="fg-sra (default; fast, multi-threaded BGZF; bare '+' lines) or fastq-dump (slower, output "
                        "byte-identical to fasterq-dump in our tests, including '+' lines). With fg-sra, chunks whose layout fg-sra "
                        "cannot represent are converted with fastq-dump automatically.")
    d.add_argument("--require-in-step", action="store_true",
                   help="fail if a requested slot has zero-length reads, whose records would be omitted (as by "
                        "fasterq-dump) so that the slots' files are not record for record in step; recommended "
                        "for cellranger and other tools that read the files in parallel")
    d.add_argument("--accept-metadata-mismatch", action="store_true",
                   help="accept the output although the archive's stored spot or base count disagrees with its "
                        "reads (by default the run fails and keeps the output in STAGING)")

    f = sub.add_parser("fetch", parents=[common], epilog=EPILOG, help="resumable parallel download of a run's .sra",
                       description="Download ACCESSION's normalized .sra from a location that NCBI's SDL API lists "
                                   "without payRequired/rehydrationRequired (AWS Open Data, falling over to NCBI) "
                                   "with N parallel Range connections to DIR/ACCESSION/ACCESSION.sra; resumable; "
                                   "size and md5 are checked at the end.")
    f.add_argument("accession", metavar="ACCESSION", help="run accession (SRR/ERR/DRR followed by digits)")
    f.add_argument("--outdir", required=True, metavar="DIR",
                   help="the file is saved as DIR/ACCESSION/ACCESSION.sra (the layout of prefetch)")
    f.add_argument("--connections", type=_positive_int, default=8, metavar="N", help="parallel connections (default 8)")
    f.add_argument("--source", choices=("auto", "aws", "ncbi"), default="auto",
                   help="aws: the AWS Open Data copy (sra-pub-run-odp, listed by SDL without payRequired); "
                        "ncbi: NCBI's own servers (as prefetch); "
                        "auto (default): aws, falling over to ncbi if the aws location is missing, fails "
                        "persistently (HTTP 403/404, repeated connection failures) or delivers a wrong md5")
    f.add_argument("--min-speed", type=_rate, default=100_000, metavar="BYTES_PER_S",
                   help="drop and resume a connection slower than this over --min-speed-time (default 100k = "
                        "100000 bytes/s; 0 = never)")
    f.add_argument("--min-speed-time", type=_seconds, default=60, metavar="S",
                   help="averaging time of --min-speed in seconds (default 60)")
    f.add_argument("--url", default=None, help="download from this URL instead of resolving through SDL")
    f.add_argument("--md5", default=None, metavar="HEX", help="expected md5 (default: from SDL)")
    f.add_argument("--size", type=_positive_int, default=None, metavar="BYTES",
                   help="expected size (default: from SDL/server)")
    f.add_argument("--allow-lite", action="store_true",
                   help="accept SRA Lite (constant qualities) if no normalized .sra is available from the "
                        "allowed sources")

    i = sub.add_parser("info", parents=[common], epilog=EPILOG, help="print the archive's read layout as JSON",
                       description="Print the read layout of a local archive as JSON: spot count, stored totals, and "
                                   "per slot the read type and lengths in the first N spots; whether fg-sra can "
                                   "convert it.")
    i.add_argument("sra", metavar="SRA_PATH", help=".sra/.sralite file, or prefetch output directory with exactly one")
    i.add_argument("--spots", type=_nonnegative_int, default=100_000, metavar="N",
                   help="spots to scan from the start (default 100000; 0 = all)")
    return p


class _Terminated(BaseException):
    pass


def _on_signal(signum, frame):
    raise _Terminated(signum)


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    setup_logging(getattr(args, "verbose", False))
    signal.signal(signal.SIGTERM, _on_signal)
    signal.signal(signal.SIGINT, _on_signal)
    try:
        if args.command == "dump":
            from .dump import dump
            return dump(args.sra, args.workdir, args.reads, threads=args.threads, chunk_spots=args.chunk_spots,
                        level=args.level, engine=args.engine, require_in_step=args.require_in_step,
                        accept_metadata_mismatch=args.accept_metadata_mismatch)
        if args.command == "fetch":
            from .fetch import fetch
            return fetch(args.accession, args.outdir, connections=args.connections, url=args.url, md5=args.md5,
                         size=args.size, allow_lite=args.allow_lite, source=args.source, min_speed=args.min_speed,
                         min_speed_time=args.min_speed_time)
        if args.command == "info":
            from .info import info
            return info(args.sra, spots=args.spots)
    except Locked as e:
        log.error("%s", e)
        return util.EXIT_LOCKED
    except UsageError as e:  # an invalid command line found after parsing it
        log.error("%s", e)
        return 2
    except SrastreamError as e:
        log.error("%s", e)
        return 1
    except BrokenPipeError:  # e.g. 'srastream info X | head': the reader is gone, not an error to report
        try:
            os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        except OSError:
            pass
        return 0
    except OSError as e:  # a file system problem (permissions, full disk, ...): a message, not a traceback
        log.error("%s", describe_oserror(e))
        log.debug("details", exc_info=True)
        return 1
    except _Terminated as e:
        if util.ABORT["reason"]:
            log.error("%s", util.ABORT["reason"])
            return util.ABORT["code"] or 1
        log.error("terminated by signal %s; rerun the same command to resume from the last checkpoint", e.args[0])
        return 128 + int(e.args[0])
    except KeyboardInterrupt:
        return 130
    finally:
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        terminate_all(grace=2)
    return 2


if __name__ == "__main__":
    sys.exit(main())
