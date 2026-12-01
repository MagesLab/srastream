"""``srastream dump``: restartable, checked conversion of a local SRA archive to
per-slot fastq.gz files (fasterq-dump ``--split-files --include-technical`` numbering).

STAGING layout (only the final hand-over writes next to DEST, via a hidden temporary file)::

    STAGING/.srastream-staging     marker: this directory belongs to srastream
    STAGING/.lock                  flock, one process per STAGING; .lock.owner: owner file
                                   with heartbeat (also where the file system has no flock)
    STAGING/state.json             checkpoint (atomic: tmp + fsync + rename + dir fsync)
    STAGING/srastream-offline.mkfg settings for sra-tools (no network access)
    STAGING/slot_<N>.<G>.fastq.gz.partial   gzip members appended per chunk (G: generation)
    STAGING/run.<G>/               FIFOs and engine log of the chunk in flight

Checkpoint protocol per chunk: the engine streams the chunk's gzip members into the
partial files; srastream fsyncs them, then atomically replaces state.json with the new
spot position, the partial sizes and the CRC-32 of the bytes each slot got in this chunk.
On restart the partials are truncated to the sizes in state.json and conversion continues
with the next spot, so that after a SIGKILL the rerun is designed to repeat at most the
chunk in flight. Before the hand-over, the partials are read once and compared with the
checksums.

Generations: every run writes, checks and hands over only partial files named after its
own lock token (generation ``G``). A run that resumes a checkpoint renames its partial
files to its own generation when nothing else can write into them any more (their last
holder released STAGING, exited on this host, or completed the conversion); a rename is
atomic, so of two runs taking over the same checkpoint at once only one gets the files.
Otherwise (the last holder may still be running: its lock was taken over after it went
stale, or it ran on another host, boot or PID namespace, where its pid cannot be checked)
the run continues in checked copies of them, so that whatever that process still writes
goes to files nobody uses any more. Files of other generations are removed.
"""

from __future__ import annotations

import errno
import gzip
import os
import re
import resource
import shutil
import threading
import time
import zlib
from pathlib import Path

from . import __version__
from .archive import (accession_of, fingerprint, id_range, locate_sra, offline_env, read_anchors, scan_layout,
                      stored_totals)
from .engines import ChunkMismatch, Context, PartialWriter, fgsra_plan, run_fastqdump, run_fgsra
from .util import (CacheBound, FileLock, Locked, LockLost, SrastreamError, UsageError, abort_run, atomic_write_json,
                   copy_durably, describe_oserror, drop_file_cache, drop_page_cache, fsync_dir, human_bytes,
                   human_count, human_duration, is_exdev, log, name_path, process_gone, read_json, require_programs,
                   same_host, set_thread_name, terminate_all, test_hook, write_all)

STATE_FORMAT = 2
MARKER = ".srastream-staging"
LOCK = ".lock"
STATE = "state.json"
SETTINGS = "srastream-offline.mkfg"  # see archive.offline_env
ENGINES = ("fg-sra", "fastq-dump")
# what a STAGING directory may hold without the marker: the lock files only (the marker is
# removed before the lock at the end of a run, and a kill can come in between)
LOCK_FILES = (LOCK, LOCK + ".owner")
# verification problems that depend only on the archive (its stored metadata against its
# reads): converting again gives the same result
METADATA_PROBLEMS = ("archive metadata says", "stored spot count")
CHECK_BLOCK = 8 << 20
PARTIAL_RE = re.compile(r"^slot_\d+\.[0-9A-Za-z]+\.fastq\.gz\.partial$")
SPACE_MARGIN = 16 << 20  # free space asked for beyond the bytes of a copy (file system metadata)


def _is_lock_file(name: str) -> bool:
    return name in LOCK_FILES or name.startswith((LOCK + ".owner.tmp.", LOCK + ".owner.stale."))


def _real(p) -> Path:
    return Path(os.path.realpath(str(p)))


def parse_read_specs(specs) -> dict:
    reads = {}
    for spec in specs:
        slot, sep, dest = spec.partition("=")
        if not sep or not slot.strip().isdigit() or not dest:
            raise UsageError("--read %r: expected SLOT=DEST, e.g. 1=out/sample_S1_L001_R1_001.fastq.gz" % spec)
        slot = int(slot)
        if slot < 1:
            raise UsageError("--read %r: slots are numbered from 1" % spec)
        if slot in reads:
            raise UsageError("--read: slot %d given twice" % slot)
        reads[slot] = Path(dest).absolute()
    if not reads:
        raise UsageError("at least one --read SLOT=DEST is required")
    real = {}
    for slot, dest in sorted(reads.items()):
        r = _real(dest)
        if r in real:
            raise UsageError("--read: slots %d and %d have the same DEST (%s)" % (real[r], slot, r))
        real[r] = slot
    return reads


def _partial_name(slot: int, gen: str) -> str:
    return "slot_%d.%s.fastq.gz.partial" % (slot, gen)


def _crc_range(fd: int, start: int, end: int) -> "int | None":
    """CRC-32 of bytes [start, end) of an open file (None if the file is shorter); what was
    read is dropped from the page cache (see util.drop_page_cache)."""
    crc, pos, dropped = 0, start, start
    try:
        while pos < end:
            b = os.pread(fd, min(CHECK_BLOCK, end - pos), pos)
            if not b:
                return None
            crc = zlib.crc32(b, crc)
            pos += len(b)
            if pos - dropped >= 256 << 20:
                drop_page_cache(fd, dropped, pos - dropped)
                dropped = pos
        return crc
    finally:
        drop_page_cache(fd, dropped, pos - dropped)


def _check_ranges(path, ranges, copy_to=None, copy_name=None):
    """Read ``path`` from the start to the end of the last range and compare the CRC-32 of
    each range (``ranges``: [[end, crc32], ...], each range starting where the one before
    ended); with ``copy_to`` (a file descriptor; ``copy_name``: its path, for messages)
    also write the bytes read there. Returns the (start, end) of the first range that
    differs or is cut short, else None. What was read is dropped from the page cache (see
    util.drop_page_cache)."""
    fd = os.open(str(path), os.O_RDONLY)
    try:
        bound = CacheBound(copy_to, 0) if copy_to is not None else None
        pos = start = dropped = 0
        for end, want in ranges:
            crc = 0
            while pos < end:
                try:
                    b = os.pread(fd, min(CHECK_BLOCK, end - pos), pos)
                except OSError as e:
                    raise name_path(e, path)
                if not b:
                    return start, end
                if copy_to is not None:
                    try:
                        write_all(copy_to, b)
                    except OSError as e:
                        raise name_path(e, copy_name)
                    bound.advance(pos + len(b))
                crc = zlib.crc32(b, crc)
                pos += len(b)
                if pos - dropped >= 256 << 20:
                    drop_page_cache(fd, dropped, pos - dropped)
                    dropped = pos
            if crc != want:
                return start, end
            start = end
        return None
    finally:
        drop_page_cache(fd)
        os.close(fd)


def _free_space(path) -> "int | None":
    try:
        return shutil.disk_usage(str(path)).free
    except OSError:
        return None


class _Scan(threading.Thread):
    """Layout scan of the next chunk, run while the current chunk converts; with
    ``anchors``, also the archive's records of the chunk's first and last spot (to check
    an fg-sra chunk's output per slot)."""

    def __init__(self, sra, first, last, env, anchors=False, parts=1):
        super().__init__(name="scan-%d" % first, daemon=True)
        self.args = (sra, first, last, env)
        self.anchors = anchors
        self.parts = parts
        self.result = None
        self.error = None
        self.start()

    def run(self):
        set_thread_name("scan")
        try:
            lay = scan_layout(*self.args, parts=self.parts)
            if self.anchors:
                sra, first, last, env = self.args
                try:
                    lay.anchors = read_anchors(sra, (first, last), env)
                except SrastreamError as e:
                    log.warning("cannot read the records of spots %d and %d for the per-slot check: %s", first,
                                last, e)
            self.result = lay
        except BaseException as e:  # noqa: BLE001
            self.error = e

    def get(self):
        while self.is_alive():
            self.join(0.25)
        if self.error is not None:
            raise self.error
        return self.result


class Dumper:
    def __init__(self, sra_path, workdir, reads: dict, threads: int, chunk_spots: int, level: int, engine: str,
                 require_in_step: bool = False, accept_metadata_mismatch: bool = False):
        if engine not in ENGINES:
            raise UsageError("--engine must be one of %s" % ", ".join(ENGINES))
        if not 1 <= level <= 9:
            raise UsageError("--level must be 1..9")
        if chunk_spots < 1:
            raise UsageError("--chunk-spots must be positive")
        if threads < 1:
            raise UsageError("--threads must be positive")
        self.reads = reads
        self.threads = threads
        self.chunk_spots = chunk_spots
        self.level = level
        self.engine = engine
        self.require_in_step = require_in_step
        self.accept_metadata_mismatch = accept_metadata_mismatch
        self.staging = Path(workdir).absolute()
        # the accession (deflines, like fasterq-dump) comes from the path as given; a symlink
        # is resolved only to read the archive
        named = locate_sra(sra_path)
        self.sra = named.resolve()
        self.accession = accession_of(named)
        st_real = _real(self.staging)
        for slot, dest in sorted(reads.items()):
            d_real = _real(dest)
            if d_real == st_real or st_real in d_real.parents:
                raise UsageError("--read %d=%s: DEST is inside --workdir %s (which is deleted at the end)" % (
                    slot, dest, self.staging))
            if d_real == self.sra:
                raise UsageError("--read %d=%s: DEST is the input archive" % (slot, dest))
        if st_real == self.sra or self.sra.parent == st_real or st_real in self.sra.parents:
            raise UsageError("--workdir %s: the input archive %s is inside it (STAGING is deleted at the end)" % (
                self.staging, self.sra))
        self.lock = None
        self.gen = None       # generation of the partial files this process creates (from its lock token)
        self.ctx = None
        self.state = None
        self.writers = []     # every PartialWriter opened, to know when nothing can write any more
        self.created = []     # directories created by this run (removed again if it is refused early)

    # ------------------------------------------------------------------ staging
    @staticmethod
    def _missing_dirs(d: Path) -> list:
        """``d`` and its ancestors that do not exist, deepest first."""
        out = []
        while not d.exists() and d != d.parent:
            out.append(d)
            d = d.parent
        return out

    def _check_dests(self):
        """Fail early, not after hours of conversion, if a DEST cannot be written: its
        directory is created and a file is created and removed there; a DEST that is a
        directory is refused."""
        for slot, dest in sorted(self.reads.items()):
            if dest.is_dir():
                raise SrastreamError("--read %d=%s: DEST is a directory" % (slot, dest))
            up = dest.parent
            while not up.exists() and up != up.parent:
                up = up.parent
            if not up.is_dir():
                raise SrastreamError("--read %d=%s: cannot create its directory: %s is not a directory" % (
                    slot, dest, up))
            try:
                missing = self._missing_dirs(dest.parent)
                dest.parent.mkdir(parents=True, exist_ok=True)
                self.created += missing
                # a name of its own: the lock is not taken yet, another run may be in its hand-over
                probe = dest.parent / (".%s.srastream-probe.%d.%s" % (dest.name, os.getpid(), os.urandom(4).hex()))
                fd = os.open(str(probe), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
                os.close(fd)
                os.unlink(str(probe))
            except OSError as e:
                raise SrastreamError("--read %d=%s: cannot write there: %s" % (slot, dest, describe_oserror(e)))

    def _prepare_staging(self):
        st = self.staging
        deadline = time.time() + float(os.environ.get("SRASTREAM_LOCK_WAIT", "10"))
        while True:
            if st.exists():
                if not st.is_dir():
                    raise SrastreamError("--workdir %s exists and is not a directory" % st)
                foreign = [p.name for p in st.iterdir() if not _is_lock_file(p.name)]
                if foreign and not (st / MARKER).exists():
                    raise SrastreamError("--workdir %s exists, is not empty and is not a srastream staging "
                                         "directory; refusing to use it" % st)
            missing = self._missing_dirs(st)
            st.mkdir(parents=True, exist_ok=True)
            self.created = missing + self.created  # STAGING first: removed before the DEST directories
            (st / MARKER).touch()
            try:
                # the previous holder may finish and remove STAGING while we wait: then start again
                self.lock = FileLock(st / LOCK, "--workdir %s" % st, on_lost=abort_run).acquire(
                    max(0.0, deadline - time.time()))
            except FileNotFoundError:
                continue
            break
        self.gen = self.lock.token.rsplit("-", 1)[-1]
        (st / MARKER).touch()
        for d in st.glob("run.*"):
            shutil.rmtree(d, ignore_errors=True)

    def _undo_setup(self):
        """A run refused before its first checkpoint (e.g. a slot the archive does not have)
        leaves nothing behind that it created: STAGING (if it holds only the marker, the
        settings and the lock) and the directories created for DESTs."""
        if self.state is not None:
            return
        st = self.staging
        if self.lock is not None and self.lock.lost is None and st in self.created:
            try:
                left = [n for n in os.listdir(st) if n not in (MARKER, SETTINGS) and not _is_lock_file(n)]
            except OSError:
                left = ["?"]
            if not left:
                for n in (SETTINGS, MARKER):
                    try:
                        (st / n).unlink()
                    except OSError:
                        pass
                self.lock.release(unlink=True)
        for d in sorted(set(self.created), key=lambda p: len(p.parts), reverse=True):
            try:
                d.rmdir()  # only if empty
            except OSError:
                pass

    def _wipe_staging(self):
        self.lock.check()
        for p in self.staging.iterdir():
            if _is_lock_file(p.name) or p.name in (MARKER, SETTINGS):
                continue
            if p.is_dir() and not p.is_symlink():
                shutil.rmtree(p)
            else:
                p.unlink()
        fsync_dir(self.staging)

    def _params(self):
        if getattr(self, "_params_cache", None) is not None:
            return dict(self._params_cache)
        fp = fingerprint(self.sra)
        self._params_cache = {"format": STATE_FORMAT, "archive_size": fp["size"], "archive_sample_sha256": fp["sample_sha256"],
                "accession": self.accession, "slots": sorted(self.reads), "engine": self.engine,
                "level": self.level}
        return dict(self._params_cache)

    def _partial(self, slot: int) -> Path:
        return self.staging / _partial_name(slot, self.state["generation"])

    def _save_state(self, state):
        """Write the checkpoint, unless our lock was taken over: checked before and once more
        right before the rename. The temporary file is ours alone (an old holder that has not
        noticed yet writes its own)."""
        self.lock.check()
        atomic_write_json(self.staging / STATE, state, tmp=self.staging / ("%s.tmp.%s" % (STATE, self.gen)),
                          before_replace=self.lock.check)

    def _save(self):
        self._save_state(self.state)

    def _holder(self) -> dict:
        h = self.lock.identity()
        h["released"] = False
        return h

    def _may_still_write(self, state: dict):
        """Who may still write into the partial files of the checkpoint (a description), or
        None if nobody can: the process that last continued it released the lock (and
        closed its files), or completed the conversion (after that its partial files are
        only handed over, not written), or it ran on this host (same boot and PID namespace)
        and has exited or held the flock we hold now. A flock holder on another host is not
        trusted: flock may work only within a node, or be lost unnoticed."""
        holder = state.get("holder") or {}
        if not holder or holder.get("released") or holder.get("token") == self.lock.token:
            return None
        if state.get("complete"):
            return None
        if same_host(holder):
            if process_gone(holder):
                return None
            if holder.get("lock") == "flock" and self.lock.kind == "flock":
                return None  # the same kernel's flock: it cannot hold it any more
        return "pid %s on host %s" % (holder.get("pid"), holder.get("host"))

    def _checkpoint_partials(self, state):
        """{slot: path} of the partial files of the checkpoint (those of a complete conversion
        may be gone: removed once their DEST was placed), or None (with a warning) if one is
        missing or shorter than the checkpoint. A run killed while renaming the files to its
        generation left some under their previous names (``taking_over``)."""
        found = {}
        before = state.get("taking_over") or {}
        for s in state["params"]["slots"]:
            want = state["partials"][str(s)]
            p = self.staging / _partial_name(s, state["generation"])
            alt = before.get(str(s))
            if not p.exists() and isinstance(alt, str) and PARTIAL_RE.match(alt) and (self.staging / alt).exists():
                p = self.staging / alt
            if state.get("complete") and not p.exists():
                continue
            if not p.exists() or p.stat().st_size < want:
                log.warning("partial output %s is missing or shorter than its checkpoint (%d bytes; truncated or "
                            "removed by something else?); starting over", p, want)
                return None
            found[s] = p
        return found

    def _drop_files(self, keep):
        """Remove the partial files and temporary checkpoint files of other generations
        (``keep``: names to keep): copies left by a run killed during a take-over, files of
        a holder whose lock was taken over. Nobody continues them (a process that still has
        one open writes into a file without a name)."""
        self.lock.check()
        n, size = 0, 0
        for name in sorted(os.listdir(self.staging)):
            if name in keep or not (PARTIAL_RE.match(name) or name.startswith(STATE + ".tmp.")):
                continue
            p = self.staging / name
            try:
                sz = p.stat().st_size
                p.unlink()
            except FileNotFoundError:
                continue
            n, size = n + 1, size + sz
        if n:
            fsync_dir(self.staging)
            log.info("removed %d file(s) of other runs that no checkpoint uses (%s)", n, human_bytes(size))

    def _continue(self, state, paths):
        """Take over a valid checkpoint (``paths``: its partial files): adopt the files, or,
        if their last holder may still write into them, continue in checked copies."""
        who = self._may_still_write(state)
        if who is not None:
            return self._fence(state, paths, who)
        return self._adopt(state, paths)

    def _adopt(self, state, paths):
        """Continue in the checkpoint's partial files, renamed to this run's generation. The
        checkpoint names the new generation, the old names and this run as holder before the
        first rename, so that a run killed in between leaves files the next run finds. A
        rename is atomic: if another run took a file first (two runs on the same STAGING at
        once, which the lock is meant to prevent), this one stops without touching it."""
        new = {s: self.staging / _partial_name(s, self.gen) for s in paths}
        state["generation"] = self.gen
        state["holder"] = self._holder()
        state["taking_over"] = {str(s): p.name for s, p in paths.items() if p != new[s]}
        self.state = state  # from here on, a release at exit may be recorded (if the checkpoint names us)
        self._save_state(state)
        for s in sorted(paths):
            if paths[s] == new[s]:
                continue
            try:
                os.rename(str(paths[s]), str(new[s]))
            except FileNotFoundError:
                if new[s].exists():  # a retried rename that had succeeded
                    continue
                self.state = None  # not ours: no release to record
                raise Locked("--workdir %s is used by another srastream process at the same time (it took the "
                             "partial file %s); stopping" % (self.staging, paths[s].name))
            test_hook("partial_renamed")
        fsync_dir(self.staging)
        state.pop("taking_over", None)  # written with the next checkpoint
        return state

    def _on_disk_generation(self):
        try:
            return read_json(self.staging / STATE).get("generation")
        except (OSError, ValueError, AttributeError):
            return None

    def _fence(self, state, paths, who):
        """Continue in fresh copies of the partial files (generation ``self.gen``): ``who``
        did not release STAGING and may still be running (its lock was taken over, or it ran
        where its pid cannot be checked), and its open files are the old ones. Each copied
        range is checked against its checksum. Returns None (start over) if the old files do
        not match."""
        new = self.gen
        total = sum(state["partials"][str(s)] for s in paths)
        log.warning("%s: STAGING was last used by %s, which did not release it and may still be running (its lock "
                    "was taken over, or it ran on another host): continuing in fresh copies of the partial files "
                    "(%s to copy), into which it cannot write", self.accession, who, human_bytes(total))
        free = _free_space(self.staging)
        if free is not None and free < total + SPACE_MARGIN:
            raise SrastreamError(
                "not enough free space in %s for the copies of the partial files: need %s, %s free. Free some "
                "space and rerun (the checkpoint is kept)" % (self.staging, human_bytes(total + SPACE_MARGIN),
                                                             human_bytes(free)))
        t0 = time.time()
        made = []
        try:
            for s in sorted(paths):
                src, dst = paths[s], self.staging / _partial_name(s, new)
                ranges = state["crc32"][str(s)]
                fd = os.open(str(dst), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
                made.append(dst)
                try:
                    bad = _check_ranges(src, ranges, copy_to=fd, copy_name=dst)
                    if bad is None and (ranges[-1][0] if ranges else 0) != state["partials"][str(s)]:
                        bad = (0, state["partials"][str(s)])
                    try:
                        os.fsync(fd)
                    except OSError as e:
                        raise name_path(e, dst)
                    drop_page_cache(fd)
                finally:
                    os.close(fd)
                if bad is not None:
                    log.warning("slot %d: bytes %d-%d of %s do not match the checksum recorded when they were "
                                "written; starting over", s, bad[0], bad[1], src)
                    for m in made:
                        m.unlink()
                    return None
            fsync_dir(self.staging)
        except BaseException:
            for m in made:
                try:
                    m.unlink()
                except OSError:
                    pass
            raise
        state["generation"] = new
        state["holder"] = self._holder()
        state.pop("taking_over", None)
        self.state = state  # from here on, a release at exit may be recorded (if the checkpoint names us)
        try:
            self._save_state(state)
        except BaseException:
            # the copies stay if the checkpoint names them (e.g. a signal right after the rename)
            if self._on_disk_generation() != new:
                for m in made:
                    try:
                        m.unlink()
                    except OSError:
                        pass
            raise
        log.info("copied and checked %s of partial files in %.1f s", human_bytes(total), time.time() - t0)
        return state

    def _load_or_init(self):
        params = self._params()
        path = self.staging / STATE
        state = None
        if path.exists():
            try:
                state = read_json(path)
            except (OSError, ValueError) as e:
                log.warning("cannot read %s (%s); starting over", path, e)
            if state is not None and state.get("params") != params:
                old = state.get("params") or {}
                diff = ", ".join("%s: %r -> %r" % (k, old.get(k), params.get(k))
                                 for k in sorted(set(old) | set(params)) if old.get(k) != params.get(k))
                log.warning("STAGING holds progress for a different input or different arguments (%s); "
                            "discarding it and starting over", diff)
                state = None
            paths = self._checkpoint_partials(state) if state is not None else None
            if paths is None:
                state = None
            else:
                self._drop_files({p.name for p in paths.values()})  # first: frees space for a copy
                state = self._continue(state, paths)
        if state is None:
            self._wipe_staging()
            first, count = id_range(self.sra, self.env)
            if count < 1:
                raise SrastreamError("%s has no spots" % self.sra)
            stored = stored_totals(self.sra, self.env)
            sample = scan_layout(self.sra, first, min(first + count - 1, first + 9_999), self.env)
            too_high = [s for s in params["slots"] if s > sample.nslots]
            if too_high:
                raise SrastreamError("%s has %d read(s) per spot (first %d spots: %s); slot(s) %s do not exist" % (
                    self.accession, sample.nslots, sample.spots,
                    ", ".join("%s x%d" % (d["reads"], d["spots"]) for d in sample.describe()["signatures"]),
                    ",".join(map(str, too_high))))
            state = {"format": STATE_FORMAT, "tool": "srastream", "tool_version": __version__, "params": params,
                     "archive": {"path": str(self.sra), "first_spot": first, "spot_count": count, "stored": stored},
                     "next_spot": first, "chunks": 0, "complete": False,
                     "generation": self.gen, "holder": self._holder(),
                     "partials": {str(s): 0 for s in params["slots"]},
                     "crc32": {str(s): [] for s in params["slots"]},
                     "written": {str(s): {"records": 0, "bases": 0} for s in params["slots"]},
                     "layout": {"spots": 0, "slots": {}},
                     "engine_chunks": {e: 0 for e in ENGINES}, "fallbacks": [],
                     "placed": {}, "elapsed": 0.0}
            for s in params["slots"]:
                with open(self.staging / _partial_name(s, self.gen), "wb") as f:
                    os.fsync(f.fileno())
            self.state = state
            self._save()
            log.info("%s: %s spots (ids %d-%d), slots %s, engine %s, chunk %s spots, gzip level %d",
                     self.accession, human_count(count), first, first + count - 1,
                     ",".join(map(str, params["slots"])), self.engine, human_count(self.chunk_spots), self.level)
        else:
            # the checkpoint names this run's generation now: the files it was taken over from go
            self._drop_files({_partial_name(s, self.gen) for s in params["slots"]} | {STATE + ".tmp." + self.gen})
            a = state["archive"]
            done = state["next_spot"] - a["first_spot"]
            log.info("%s: resuming from checkpoint: %s of %s spots done (%d chunk%s)%s", self.accession,
                     human_count(done), human_count(a["spot_count"]), state["chunks"],
                     "" if state["chunks"] == 1 else "s",
                     ", conversion complete" if state.get("complete") else "")

    # ------------------------------------------------------------------ main
    def run(self) -> int:
        t_start = time.time()
        # before anything is created
        require_programs(["vdb-dump", "sra-stat", "fastq-dump"] + (["fg-sra"] if self.engine == "fg-sra" else []))
        try:
            self._check_dests()
            self._prepare_staging()
            self.env = offline_env(self.staging)
            self._check_failure_record()
            self._load_or_init()
        except SrastreamError as e:
            if not isinstance(e, Locked):
                self._undo_setup()
            raise
        if not self.state.get("complete"):
            self._convert()
            self._verify_or_discard()
            self._complete()
        self._finalize()
        me = resource.getrusage(resource.RUSAGE_SELF)
        kids = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu_me, cpu_kids = me.ru_utime + me.ru_stime, kids.ru_utime + kids.ru_stime
        log.info("%s: done in %s; CPU time %.1f s: child processes %.1f s (engine, layout scans), srastream %.1f s "
                 "(of which output relay %.1f s)", self.accession, human_duration(time.time() - t_start),
                 cpu_me + cpu_kids, cpu_kids, cpu_me, self.ctx.relay_cpu if self.ctx else 0.0)
        return 0

    def _writer(self, slot: int, size: int) -> PartialWriter:
        w = PartialWriter(self._partial(slot), size, guard=self.lock.raise_if_lost)
        self.writers.append(w)
        return w

    def _record_checksums(self, slot: int, w: PartialWriter):
        """Close the writer's current range at a checkpoint: its CRC-32 goes into the state."""
        start, end, crc = w.checkpoint()
        ranges = self.state["crc32"][str(slot)]
        if start != (ranges[-1][0] if ranges else 0):  # pragma: no cover - internal consistency
            raise SrastreamError("internal error: slot %d: checksum range starts at %d, the last one ended at %s" % (
                slot, start, ranges[-1][0] if ranges else 0))
        if end > start:
            ranges.append([end, crc])

    def _convert(self):
        st = self.state
        a = st["archive"]
        last_spot = a["first_spot"] + a["spot_count"] - 1
        writers = {s: self._writer(s, st["partials"][str(s)]) for s in self.reads}
        self.ctx = Context(self.sra, self.accession, self.env, self.staging, writers, self.threads, self.level,
                           full_plus=(self.engine == "fastq-dump"), run_id=self.gen)
        try:
            pos = st["next_spot"]
            anchors = self.engine == "fg-sra"
            # one vdb-dump per 3 threads: the layout scan of the next chunk (~0.5 us of CPU per spot, single-
            # threaded; fg-sra needs ~2-5 us per spot) must not take longer than the conversion of this one
            parts = max(1, -(-self.threads // 3))
            scan = _Scan(self.sra, pos, min(pos + self.chunk_spots - 1, last_spot), self.env, anchors, parts) \
                if pos <= last_spot else None
            t_run = time.time()
            done_at_start = pos - a["first_spot"]
            while pos <= last_spot:
                end = min(pos + self.chunk_spots - 1, last_spot)
                t0 = time.time()
                this_scan = scan
                if this_scan.is_alive() and self.engine == "fg-sra":
                    # Full scan still running (first chunk): plan from the chunk's first spots;
                    # run_fgsra re-checks the plan against the full scan before accepting the chunk.
                    plan_lay = scan_layout(self.sra, pos, min(end, pos + 9_999), self.env)
                else:
                    plan_lay = this_scan.get()
                if end < last_spot:
                    scan = _Scan(self.sra, end + 1, min(end + self.chunk_spots, last_spot), self.env, anchors,
                                 parts)
                before = {s: w.size for s, w in writers.items()}
                engine = self.engine
                plan = None
                self._check_in_step(plan_lay, pos, end)
                if engine == "fg-sra":
                    plan, reason = fgsra_plan(plan_lay, sorted(self.reads))
                    if plan is None:
                        log.warning("spots %d-%d: %s; converting this chunk with fastq-dump", pos, end, reason)
                        engine = "fastq-dump"
                        st["fallbacks"].append({"first": pos, "last": end, "reason": reason})
                try:
                    if engine == "fg-sra":
                        try:
                            res = run_fgsra(self.ctx, pos, end, this_scan.get, plan, sorted(self.reads))
                        except ChunkMismatch as e:
                            # --require-in-step: fail now if the chunk's full layout scan shows zero-length
                            # reads, instead of converting the chunk again only to fail after it
                            self._check_in_step(this_scan.get(), pos, end)
                            self.lock.check()  # the partials are not ours to truncate after a take-over
                            log.warning("%s; redoing spots %d-%d with fastq-dump", e, pos, end)
                            st["fallbacks"].append({"first": pos, "last": end, "reason": str(e)})
                            for s, w in writers.items():
                                w.truncate(before[s])
                            engine = "fastq-dump"
                            res = run_fastqdump(self.ctx, pos, end, this_scan.get())
                    else:
                        res = run_fastqdump(self.ctx, pos, end, this_scan.get())
                except BaseException:
                    # the partials are not tidied up here: the restart truncates them to the
                    # checkpoint anyway, and after a lost lock they are another process's
                    terminate_all()
                    raise
                lay = this_scan.get()
                self._check_in_step(lay, pos, end)
                for w in writers.values():
                    w.sync()
                test_hook("data_synced")
                st["next_spot"] = end + 1
                st["chunks"] += 1
                st["engine_chunks"][engine] += 1
                for s, w in writers.items():
                    st["partials"][str(s)] = w.size
                    self._record_checksums(s, w)
                    wr = st["written"][str(s)]
                    wr["records"] += res[s]["records"]
                    wr["bases"] += res[s]["bases"]
                agg = st["layout"]
                agg["spots"] += lay.spots
                for s, d in lay.to_json()["slots"].items():
                    t = agg["slots"].setdefault(s, {"records": 0, "bases": 0, "empty": 0})
                    for k in t:
                        t[k] += d[k]
                st["elapsed"] = st.get("elapsed", 0.0) + (time.time() - t0)
                self._save()
                test_hook("checkpoint_written")
                # the pages of the archive which this chunk read are clean but charged to the job's memory cgroup
                # like the output's, and a large archive is 40-50 GB. Spot ranges do not map to byte ranges (the
                # archive is columnar), so the whole file is dropped: the next chunk reads other blobs anyway, and
                # what the running scan of the next chunk loses is read again at disk speed.
                drop_file_cache(self.sra)
                dt = time.time() - t0
                done = end + 1 - a["first_spot"]
                rate = (done - done_at_start) / max(1e-9, time.time() - t_run)
                eta = (last_spot - end) / rate if rate > 0 else 0
                log.info("chunk %d: spots %d-%d (%s) via %s in %s, %s spots/s; +%s; total %s/%s spots (%.1f%%), "
                         "output %s, ETA %s", st["chunks"], pos, end, human_count(end - pos + 1), engine,
                         human_duration(dt), human_count((end - pos + 1) / max(dt, 1e-9)),
                         human_bytes(sum(w.size - before[s] for s, w in writers.items())),
                         human_count(done), human_count(a["spot_count"]), 100.0 * done / a["spot_count"],
                         human_bytes(sum(w.size for w in writers.values())), human_duration(eta))
                pos = end + 1
        finally:
            for w in writers.values():
                w.close()

    # ------------------------------------------------------------------ verification
    def _failure_record_path(self) -> Path:
        return self.staging.parent / ("%s.failed-state.json" % self.staging.name)

    def _check_failure_record(self):
        """Fail fast instead of converting for hours again: the final verification of this
        input (same archive and arguments) failed twice with the same problems."""
        path = self._failure_record_path()
        try:
            rec = read_json(path)
        except FileNotFoundError:
            return
        except (OSError, ValueError) as e:
            log.warning("cannot read %s (%s); ignoring it", path, e)
            return
        fails = (rec.get("failures") or []) if rec.get("params") == self._params() else []
        if len(fails) >= 2 and fails[-1].get("problems") == fails[-2].get("problems"):
            raise SrastreamError(
                "the final verification of this input (same archive and arguments) failed %d times with the same "
                "problems:\n  %s\nConverting again would give the same result, so srastream stops here. Details "
                "are in %s; delete that file to try once more." % (
                    len(fails), "\n  ".join(fails[-1]["problems"]), path))
        if fails:
            log.warning("the final verification of this input failed before (%s, see %s); converting it again",
                        "; ".join(fails[-1].get("problems") or []), path)

    def _verify_or_discard(self):
        """Problems with the archive's stored metadata (its stored totals disagree with its
        reads) do not change by converting again: the progress is kept, so that a rerun
        fails again in seconds, or accepts the output with ``--accept-metadata-mismatch``.
        Problems with the output cannot be fixed by resuming (the checkpoint covers the whole
        archive, a rerun would only verify the same partials again): the progress is
        discarded, so that the next run converts from scratch, and recorded in
        ``<STAGING>.failed-state.json`` next to STAGING; if the same problems come back, the
        run after that stops at once."""
        problems, metadata, instep = self._verify()
        if problems:
            path = self._failure_record_path()
            rec = {}
            try:
                rec = read_json(path)
            except (OSError, ValueError):
                pass
            fails = list(rec.get("failures") or []) if rec.get("params") == self._params() else []
            fails.append({"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "problems": problems,
                          "tool_version": __version__})
            # the checkpoint goes first: a run killed before STAGING is wiped must leave a rerun that converts
            # again, not one that resumes this checkpoint and records the same failure without converting
            self.lock.check()
            try:
                (self.staging / STATE).unlink()
            except FileNotFoundError:
                pass
            fsync_dir(self.staging)
            try:
                atomic_write_json(path, {"params": self._params(), "failures": fails, "state": self.state})
                kept = "; recorded with its checkpoint in %s" % path
            except OSError:
                kept = ""
            test_hook("failure_recorded")
            self._wipe_staging()
            raise SrastreamError("verification failed:\n  %s\nThe conversion's progress was discarded%s; %s" % (
                "\n  ".join(problems + metadata), kept,
                "a rerun converts from scratch." if len(fails) < 2 or fails[-1]["problems"] != fails[-2]["problems"]
                else "the same problems as in the previous attempt, so a rerun stops at once (delete %s to try "
                     "once more)." % path))
        if instep:
            raise SrastreamError("verification failed: %s. The output is kept in %s; a rerun without "
                                 "--require-in-step places it." % (instep, self.staging))
        if metadata:
            if self.accept_metadata_mismatch:
                for m in metadata:
                    log.warning("accepted (--accept-metadata-mismatch): %s", m)
            else:
                raise SrastreamError(
                    "verification failed:\n  %s\nThe archive's stored totals disagree with its reads. This is a "
                    "property of the archive: converting again gives the same result. The output written from the "
                    "reads (every read the layout scans counted, each slot checked) is kept in %s; rerun with "
                    "--accept-metadata-mismatch to accept it, or delete that directory." % (
                        "\n  ".join(metadata), self.staging))
        try:
            self._failure_record_path().unlink()
        except FileNotFoundError:
            pass

    def _check_in_step(self, lay, first, last):
        """--require-in-step: fail as soon as a requested slot has a zero-length read (its
        record would be omitted, as by fasterq-dump, and the files would not be in step)."""
        if not self.require_in_step:
            return
        bad = {s: lay.empty.get(s, 0) for s in sorted(self.reads) if lay.empty.get(s, 0)}
        missing = [s for s in sorted(self.reads) if s > lay.nslots and lay.spots]
        if bad or missing:
            raise SrastreamError(
                "--require-in-step: spots %d-%d: %s; their records would be omitted (as by fasterq-dump) and the "
                "slots' files would not be record for record in step. Without --require-in-step srastream writes "
                "them anyway (with a warning)." % (first, last, "; ".join(
                    ["slot %d has %d zero-length reads" % kv for kv in bad.items()] +
                    ["slot %d does not exist" % s for s in missing])))

    def _checksum_problems(self) -> list:
        """Read every partial file once and compare each chunk's bytes with the CRC-32
        recorded when they were written (catches bytes changed afterwards: by the storage, or
        by another process writing into STAGING). The chunks are checked by up to
        ``--threads`` threads (zlib releases the GIL)."""
        st = self.state
        problems = []
        work = []  # (slot, start, end, crc32)
        for s in sorted(self.reads):
            ranges = st["crc32"][str(s)]
            size = st["partials"][str(s)]
            if (ranges[-1][0] if ranges else 0) != size:
                problems.append("slot %d: the checksums cover %d bytes, the checkpoint %d" % (
                    s, ranges[-1][0] if ranges else 0, size))
                continue
            start = 0
            for end, crc in ranges:
                work.append((s, start, end, crc))
                start = end
        work.sort(key=lambda w: w[1] - w[2])  # largest first
        results = {}
        lock = threading.Lock()

        def worker():
            set_thread_name("checksums")
            fds = {}
            try:
                while True:
                    with lock:
                        if not work:
                            return
                        s, start, end, crc = work.pop(0)
                    if s not in fds:
                        fds[s] = os.open(str(self._partial(s)), os.O_RDONLY)
                    ok = _crc_range(fds[s], start, end) == crc
                    with lock:
                        results[(s, start, end)] = ok
            except BaseException as e:  # noqa: BLE001 - reported by the main thread
                with lock:
                    results["error"] = e
                    work.clear()
            finally:
                for fd in fds.values():
                    os.close(fd)
        t0 = time.time()
        total = sum(w[2] - w[1] for w in work)
        threads = [threading.Thread(target=worker, name="checksums", daemon=True)
                   for _ in range(max(1, min(self.threads, len(work))))]
        for t in threads:
            t.start()
        for t in threads:
            while t.is_alive():
                t.join(0.25)
        if "error" in results:
            raise results.pop("error")
        for (s, start, end), ok in sorted(results.items()):
            if not ok:
                problems.append("slot %d: bytes %d-%d of the partial file do not match the checksum recorded when "
                                "they were written" % (s, start, end))
        dt = time.time() - t0
        log.info("checked the checksums of %s of output in %.1f s (%s/s)", human_bytes(total), dt,
                 human_bytes(total / max(dt, 1e-3)))
        return problems

    def _verify(self):
        """(problems with the output, problems with the archive's stored metadata)."""
        st = self.state
        a = st["archive"]
        agg = st["layout"]
        problems, metadata = [], []
        if st["next_spot"] != a["first_spot"] + a["spot_count"]:
            problems.append("converted up to spot %d, archive ends at %d" % (
                st["next_spot"] - 1, a["first_spot"] + a["spot_count"] - 1))
        if agg["spots"] != a["spot_count"]:
            problems.append("layout scans covered %d spots, archive has %d" % (agg["spots"], a["spot_count"]))
        stored = a.get("stored") or {}
        if "spot_count" in stored and stored["spot_count"] != a["spot_count"]:
            metadata.append("stored spot count %d != %d rows" % (stored["spot_count"], a["spot_count"]))
        total_bases = sum(d["bases"] for d in agg["slots"].values())
        if "base_count" in stored:
            if stored["base_count"] != total_bases:
                metadata.append("archive metadata says %d bases, the reads have %d" % (stored["base_count"],
                                                                                      total_bases))
        else:
            log.warning("archive has no stored base count; total bases not cross-checked")
        records = {}
        for s in sorted(self.reads):
            w = st["written"][str(s)]
            exp = agg["slots"].get(str(s), {"records": 0, "bases": 0, "empty": 0})
            records[s] = w["records"]
            if (w["records"], w["bases"]) != (exp["records"], exp["bases"]):
                problems.append("slot %d: wrote %d records / %d bases, archive has %d / %d" % (
                    s, w["records"], w["bases"], exp["records"], exp["bases"]))
            p = self._partial(s)
            if p.stat().st_size != st["partials"][str(s)]:
                problems.append("slot %d: partial file is %d bytes, checkpoint says %d" % (
                    s, p.stat().st_size, st["partials"][str(s)]))
            if exp["records"] == 0:
                log.warning("slot %d has no non-empty reads in this run: its output is an empty fastq.gz "
                            "(fasterq-dump would not create %s_%d.fastq at all)", s, self.accession, s)
            elif exp["empty"]:
                log.warning("slot %d: %d spots have a zero-length read there; like fasterq-dump, those records "
                            "are omitted, so this file is not record-for-record in step with the other slots",
                            s, exp["empty"])
        instep = None
        if self.require_in_step and len(set(records.values())) > 1:
            instep = "--require-in-step: the slots have different record counts (%s)" % ", ".join(
                "slot %d: %d" % kv for kv in sorted(records.items()))
        if problems or instep or (metadata and not self.accept_metadata_mismatch):
            return problems, metadata, instep
        # the output itself, read once: only when everything else passed (a run that fails for the archive's
        # metadata fails again in seconds)
        problems = self._checksum_problems()
        if problems:
            return problems, metadata, instep
        log.info("checked: %s spots%s; %s", human_count(a["spot_count"]),
                 ", %s bases match the archive metadata" % human_count(total_bases)
                 if "base_count" in stored and not metadata else "",
                 "; ".join("slot %d: %s records, %s bases" % (s, human_count(st["written"][str(s)]["records"]),
                                                             human_count(st["written"][str(s)]["bases"]))
                           for s in sorted(self.reads)))
        if any(st["engine_chunks"].values()):
            log.info("chunks per engine: %s", ", ".join("%s %d" % kv for kv in st["engine_chunks"].items()))
        return problems, metadata, instep

    def _complete(self):
        """Mark the conversion complete. A slot without any record gets one empty gzip member
        so that DEST is a valid (empty) gzip file."""
        for s in sorted(self.reads):
            if self.state["partials"][str(s)] == 0:
                w = self._writer(s, 0)
                try:
                    w.write(gzip.compress(b"", 1, mtime=0))
                    w.sync()
                    self.state["partials"][str(s)] = w.size
                    self._record_checksums(s, w)
                finally:
                    w.close()
        self.state["complete"] = True
        self._save()
        test_hook("complete_written")

    # ------------------------------------------------------------------ finalize
    def _place(self, src: Path, dest: Path):
        self.lock.check()
        try:
            self._place1(src, dest)
        except OSError as e:
            raise SrastreamError("cannot place %s: %s (the conversion is complete and kept in %s; rerun to retry "
                                 "the hand-over)" % (dest, describe_oserror(e), self.staging))

    def _place1(self, src: Path, dest: Path):
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.parent / (".%s.srastream-tmp" % dest.name)
        if tmp.exists():
            tmp.unlink()
        try:
            try:
                if os.environ.get("SRASTREAM_TEST_NO_HARDLINK"):  # tests: STAGING and DEST on different file systems
                    raise OSError(errno.EXDEV, os.strerror(errno.EXDEV))
                os.link(str(src), str(tmp))
            except OSError as e:
                if not is_exdev(e):
                    raise
                need, free = src.stat().st_size, _free_space(dest.parent)
                if free is not None and free < need + SPACE_MARGIN:
                    raise OSError(errno.ENOSPC, "not enough free space to copy it there from STAGING (another file "
                                  "system): need %s, %s free" % (human_bytes(need + SPACE_MARGIN), human_bytes(free)),
                                  str(dest.parent))
                log.info("copying %s to %s (different file system)", src.name, dest)
                copy_durably(src, tmp)
            os.replace(str(tmp), str(dest))
        except BaseException:  # e.g. ENOSPC while copying: do not leave the temporary file next to DEST
            try:
                tmp.unlink()
            except OSError:
                pass
            raise
        fsync_dir(dest.parent)

    @staticmethod
    def _dest_id(dest: Path):
        st = dest.stat()
        return {"size": st.st_size, "dev": st.st_dev, "ino": st.st_ino, "mtime_ns": st.st_mtime_ns}

    def _is_placed(self, slot: int, dest: Path) -> bool:
        """DEST was placed by this conversion (recorded in the checkpoint after the rename,
        so that a resumed hand-over across file systems does not copy it again) and is
        still the same file."""
        rec = self.state.setdefault("placed", {}).get(str(slot))
        try:
            return rec is not None and rec.get("dest") == str(dest) and \
                {k: rec.get(k) for k in ("size", "dev", "ino", "mtime_ns")} == self._dest_id(dest) and \
                rec["size"] == self.state["partials"][str(slot)]
        except OSError:
            return False

    def _finalize(self):
        st = self.state
        missing = []
        for s, dest in sorted(self.reads.items()):
            p = self._partial(s)
            size = st["partials"][str(s)]
            if p.exists():
                have = p.stat().st_size
                if have > size:  # written to after the checkpoint (cannot happen with srastream alone)
                    self.lock.check()
                    log.warning("partial output %s has %d bytes, checkpoint says %d; truncating", p, have, size)
                    os.truncate(str(p), size)
                elif have < size:
                    log.warning("partial output %s has %d bytes, fewer than the %d of the checkpoint (truncated by "
                                "something else?); starting over", p, have, size)
                    self._wipe_staging()
                    self._load_or_init()
                    self._convert()
                    self._verify_or_discard()
                    self._complete()
                    return self._finalize()
                if self._is_placed(s, dest):
                    log.info("slot %d: %s already in place", s, dest)
                elif not (dest.exists() and os.path.samefile(dest, p)):
                    self._place(p, dest)
                    test_hook("dest_placed")
                    rec = self._dest_id(dest)
                    rec["dest"] = str(dest)
                    st.setdefault("placed", {})[str(s)] = rec
                    self._save()
            elif not (dest.exists() and dest.stat().st_size == size):
                missing.append(str(dest))
        if missing:
            # Only possible if a previous run was killed while deleting STAGING *and* DEST was
            # removed afterwards (e.g. by the workflow engine after the failed job).
            log.warning("finished outputs %s are gone and their partials were already removed; starting over",
                        ", ".join(missing))
            self._wipe_staging()
            self._load_or_init()
            self._convert()
            self._verify_or_discard()
            self._complete()
            return self._finalize()
        for s, dest in sorted(self.reads.items()):
            log.info("slot %d -> %s (%s)", s, dest, human_bytes(dest.stat().st_size))
        # cleanup: everything but the checkpoint, the marker and the lock first, then the
        # checkpoint, the marker, the lock and the directory. A directory left with only the
        # lock files is accepted as STAGING by the next run.
        self.lock.check()
        for p in sorted(self.staging.iterdir()):
            if p.name in (STATE, MARKER) or _is_lock_file(p.name):
                continue
            if p.is_dir() and not p.is_symlink():
                shutil.rmtree(p)
            else:
                p.unlink()
            test_hook("cleanup_step")
        (self.staging / STATE).unlink()
        fsync_dir(self.staging)
        try:
            (self.staging / MARKER).unlink()
        except FileNotFoundError:
            pass
        test_hook("marker_removed")
        self.lock.release(unlink=True)
        try:
            self.staging.rmdir()
        except OSError as e:
            log.warning("could not remove %s: %s", self.staging, e)

    # ------------------------------------------------------------------ exit
    def lock_lost(self):
        """LockLost if our lock was taken over (checked now), else None."""
        if self.lock is None:
            return None
        try:
            self.lock.check(notify=False)
        except LockLost as e:
            return e
        return None

    def _mark_released(self):
        """At exit, once nothing can write into the partial files any more: record in the
        checkpoint that its holder let go, so that the next run, wherever it runs, can
        continue in the same files without copying them."""
        if self.lock is None or self.lock.lost is not None or self.state is None or self.gen is None:
            return
        if any(w.fd is not None for w in self.writers):
            return  # a write did not finish: the next run must not rely on these files being left alone
        path = self.staging / STATE
        try:
            cur = read_json(path)
        except (OSError, ValueError):
            return  # no checkpoint (finished, wiped, or never written)
        h = cur.get("holder") or {}
        if h.get("token") != self.lock.token or h.get("released"):
            return
        h["released"] = True
        try:
            self._save_state(cur)
        except (OSError, SrastreamError) as e:
            log.debug("could not record the release in the checkpoint: %s", e)

    def close(self):
        try:
            self._mark_released()
        finally:
            if self.lock is not None:
                self.lock.release()

    @staticmethod
    def kill_children():
        terminate_all(grace=2)


def dump(sra_path, workdir, read_specs, threads=None, chunk_spots=50_000_000, level=1, engine="fg-sra",
         require_in_step=False, accept_metadata_mismatch=False) -> int:
    reads = parse_read_specs(read_specs)
    if threads is None:
        threads = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    d = Dumper(sra_path, workdir, reads, threads, chunk_spots, level, engine, require_in_step,
               accept_metadata_mismatch)
    try:
        return d.run()
    except BaseException as e:
        d.kill_children()
        # a run whose lock was taken over fails in many ways (its chunk directory was removed, its engine
        # killed ...): report that, with the exit status of a lost lock, rather than the symptom
        if isinstance(e, Exception) and not isinstance(e, LockLost):
            lost = d.lock_lost()
            if lost is not None:
                raise lost from e
        raise
    finally:
        d.close()
