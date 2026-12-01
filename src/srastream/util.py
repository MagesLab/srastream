"""Small helpers: logging, errors, durable file operations, child processes."""

from __future__ import annotations

import ctypes
import ctypes.util
import errno
import fcntl
import hashlib
import json
import logging
import os
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time

log = logging.getLogger("srastream")


class SrastreamError(Exception):
    """An error with a message meant for the user; exits nonzero without a traceback."""


class UsageError(SrastreamError):
    """An invalid command line found after parsing (e.g. a malformed --read): exit status 2."""


def setup_logging(verbose: bool = False) -> None:
    h = logging.StreamHandler(sys.stderr)
    h.setFormatter(logging.Formatter("%(asctime)s srastream %(levelname)s: %(message)s", "%Y-%m-%d %H:%M:%S"))
    log.handlers[:] = [h]
    log.setLevel(logging.DEBUG if verbose else logging.INFO)
    log.propagate = False


# --------------------------------------------------------------------------- formatting

def human_bytes(n) -> str:
    n = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1000 or unit == "TB":
            return ("%.0f %s" if unit == "B" else "%.2f %s") % (n, unit)
        n /= 1000.0
    return str(n)


def human_duration(s) -> str:
    s = int(round(s))
    h, rem = divmod(s, 3600)
    m, sec = divmod(rem, 60)
    return "%dh%02dm%02ds" % (h, m, sec) if h else ("%dm%02ds" % (m, sec) if m else "%ds" % sec)


def human_count(n) -> str:
    n = float(n)
    if n >= 1e9:
        return "%.2f G" % (n / 1e9)
    if n >= 1e6:
        return "%.2f M" % (n / 1e6)
    if n >= 1e3:
        return "%.1f k" % (n / 1e3)
    return "%d" % n


# --------------------------------------------------------------------------- durability

def fsync_dir(path) -> None:
    try:
        fd = os.open(str(path), os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    except OSError:
        return
    try:
        os.fsync(fd)
    except OSError:
        pass
    finally:
        os.close(fd)


def name_path(e: OSError, path) -> OSError:
    """Attach ``path`` to an OSError raised without one (e.g. by ``os.write``), so that the
    message says which file it was."""
    if path is not None and getattr(e, "filename", None) is None:
        e.filename = os.fspath(path)
    return e


def atomic_write_bytes(path, data: bytes, tmp=None, before_replace=None) -> None:
    """Write ``data`` to ``path`` atomically and durably: tmp file, fsync, rename, fsync dir.
    ``tmp``: name of the temporary file (default ``path + '.tmp'``; give a name of its own
    where another process might write the same file); ``before_replace()`` is called just
    before the rename and may raise to prevent it (e.g. a lock check)."""
    path = os.fspath(path)
    tmp = os.fspath(tmp) if tmp is not None else path + ".tmp"
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    try:
        view = memoryview(data)
        while view:
            n = os.write(fd, view)
            view = view[n:]
        os.fsync(fd)
    except OSError as e:
        raise name_path(e, tmp)
    finally:
        os.close(fd)
    test_hook("state_tmp_written")
    if before_replace is not None:
        try:
            before_replace()
        except BaseException:
            try:
                os.unlink(tmp)
            except OSError:
                pass
            raise
    os.replace(tmp, path)
    test_hook("state_replaced")
    fsync_dir(os.path.dirname(path) or ".")


def atomic_write_json(path, obj, tmp=None, before_replace=None) -> None:
    atomic_write_bytes(path, (json.dumps(obj, indent=1, sort_keys=True) + "\n").encode(), tmp, before_replace)


def read_json(path):
    with open(path, "rb") as f:
        return json.loads(f.read().decode())


def write_all(fd: int, data) -> None:
    view = memoryview(data)
    while view:
        n = os.write(fd, view)
        view = view[n:]


def drop_page_cache(fd: int, offset: int = 0, length: int = 0) -> None:
    """Ask the kernel to drop the clean cached pages of a range of a file (default: all of it).

    Many batch schedulers (e.g. Slurm with cgroup memory limits) charge the page cache of
    what a job reads and writes to the job's memory, so a job that streams tens of GB
    through it can be killed although its processes hold a few hundred MB. Clean pages are
    reclaimable anyway; dropping them keeps the accounting down. Dirty pages are not
    dropped by this call: write them back first (fsync, or ``write_back``)."""
    if hasattr(os, "posix_fadvise"):
        try:
            os.posix_fadvise(fd, offset, length, os.POSIX_FADV_DONTNEED)
        except OSError:
            pass


def drop_file_cache(path) -> None:
    """``drop_page_cache`` for a file we only read (e.g. the archive after each chunk)."""
    try:
        fd = os.open(str(path), os.O_RDONLY)
    except OSError:
        return
    try:
        drop_page_cache(fd)
    finally:
        os.close(fd)


# sync_file_range(2) is not in the os module; without it (not Linux, no libc) the writers
# fall back to fdatasync, which is slower but has the same effect on the page cache.
_SYNC_FILE_RANGE_WAIT_BEFORE, _SYNC_FILE_RANGE_WRITE, _SYNC_FILE_RANGE_WAIT_AFTER = 1, 2, 4
_sync_file_range = None
if sys.platform.startswith("linux"):
    try:
        _libc_sfr = ctypes.CDLL(ctypes.util.find_library("c") or "libc.so.6", use_errno=True)
        _sync_file_range = _libc_sfr.sync_file_range
        _sync_file_range.argtypes = (ctypes.c_int, ctypes.c_int64, ctypes.c_int64, ctypes.c_uint)
        _sync_file_range.restype = ctypes.c_int
    except (OSError, AttributeError):  # pragma: no cover
        _sync_file_range = None


_prctl = None
if sys.platform.startswith("linux"):
    try:
        _prctl = ctypes.CDLL(None, use_errno=True).prctl
    except (OSError, AttributeError):  # pragma: no cover
        _prctl = None


def set_thread_name(name: str) -> None:
    """Name the calling thread for the kernel (``top -H``, ``/proc/PID/task/*/comm``), so
    that the CPU time of srastream's own threads (output relay, layout scans) can be told
    apart. Linux only; 15 characters."""
    if _prctl is not None:
        try:
            _prctl(15, ctypes.c_char_p(name.encode()[:15]), 0, 0, 0)  # PR_SET_NAME
        except Exception:  # noqa: BLE001 - cosmetic only
            pass


F_SETPIPE_SZ = getattr(fcntl, "F_SETPIPE_SZ", 1031)


def enlarge_pipe(fd: int, size: int = 1 << 20) -> int:
    """Raise the capacity of a pipe or FIFO (Linux: default 64 KiB) to ``size``, capped by
    /proc/sys/fs/pipe-max-size; returns the new capacity, 0 if it could not be changed.
    Larger reads mean fewer wake-ups and system calls for the same bytes."""
    try:
        with open("/proc/sys/fs/pipe-max-size") as f:
            size = min(size, int(f.read()))
    except (OSError, ValueError):
        pass
    try:
        return fcntl.fcntl(fd, F_SETPIPE_SZ, size)
    except OSError:
        return 0


def write_back(fd: int, offset: int, length: int, wait: bool) -> None:
    """Start the write-back of a range of a file (``wait=False``) or complete it
    (``wait=True``), without the durability of fsync: only to keep dirty pages from piling
    up between the fsyncs of the checkpoints."""
    if length <= 0:
        return
    if _sync_file_range is not None:
        flags = (_SYNC_FILE_RANGE_WAIT_BEFORE | _SYNC_FILE_RANGE_WRITE | _SYNC_FILE_RANGE_WAIT_AFTER) if wait \
            else _SYNC_FILE_RANGE_WRITE
        if _sync_file_range(fd, offset, length, flags) == 0:
            return
    if wait:
        try:
            os.fdatasync(fd)
        except OSError:
            pass


class CacheBound:
    """Keeps the page cache of a file which is written sequentially to about two windows.

    Every ``window`` bytes the write-back of the newest window is started, and the window
    before it is waited for and dropped from the cache - the pattern of writing a large
    file without filling memory with dirty pages. Dirty pages wait for the file system,
    so in a memory cgroup they cannot be reclaimed when memory gets tight, and a job
    writing a large file can be killed for page cache it cannot control. Between two
    checkpoints a chunk of a large run writes several GB, so the fsync at the checkpoint
    alone is not enough."""

    WINDOW = 64 << 20

    def __init__(self, fd: int, start: int, window: int = None):
        self.fd = fd
        self.window = window or self.WINDOW
        self.reset(start)

    def reset(self, start: int) -> None:
        """The file was truncated or reopened at ``start``: nothing beyond it is pending."""
        self.kicked = start  # write-back started up to here
        self.dropped = start  # written back and dropped up to here

    def advance(self, size: int) -> None:
        """The file has ``size`` bytes now."""
        if size - self.kicked < self.window:
            return
        write_back(self.fd, self.kicked, size - self.kicked, wait=False)
        if self.kicked > self.dropped:
            write_back(self.fd, self.dropped, self.kicked - self.dropped, wait=True)
            drop_page_cache(self.fd, self.dropped, self.kicked - self.dropped)
            self.dropped = self.kicked
        self.kicked = size


def copy_durably(src, dst) -> None:
    try:
        with open(src, "rb") as fi, open(dst, "wb") as fo:
            bound = CacheBound(fo.fileno(), 0)
            while True:
                try:
                    b = fi.read(8 << 20)
                except OSError as e:
                    raise name_path(e, src)
                if not b:
                    break
                test_fail("copy_write")
                fo.write(b)
                fo.flush()
                bound.advance(fo.tell())
            fo.flush()
            os.fsync(fo.fileno())
            drop_page_cache(fo.fileno())
            drop_page_cache(fi.fileno())
    except OSError as e:
        raise name_path(e, dst)


# --------------------------------------------------------------------------- test hooks

def test_hook(point: str) -> None:
    """Fault injection for the restart tests: ``SRASTREAM_TEST_KILL=point[:n[:SIG]]`` makes
    the process send itself SIGKILL (or SIG, e.g. TERM) the n-th time (default 1st) it
    passes ``point``."""
    spec = os.environ.get("SRASTREAM_TEST_KILL")
    if not spec:
        return
    name, nth, sig = (spec.split(":") + ["", ""])[:3]
    if name != point:
        return
    with _hook_lock:
        cnt = _hook_counts[point] = _hook_counts.get(point, 0) + 1
    if cnt == int(nth or 1) or (cnt > int(nth or 1) and not sig):
        signum = getattr(signal, "SIG" + (sig or "KILL"))
        sys.stderr.write("srastream: TEST: %s at %s (#%d)\n" % (signal.Signals(signum).name, point, cnt))
        sys.stderr.flush()
        os.kill(os.getpid(), signum)


_hook_counts = {}
_hook_lock = threading.Lock()


_fail_counts = {}


def test_fail(point: str) -> None:
    """Fault injection: ``SRASTREAM_TEST_FAIL=point:n:ERRNO`` makes the n-th pass of
    ``point`` (and every later one) raise OSError(ERRNO), e.g. ``partial_write:5:ENOSPC``."""
    spec = os.environ.get("SRASTREAM_TEST_FAIL")
    if not spec:
        return
    name, nth, err = (spec.split(":") + ["", ""])[:3]
    if name != point:
        return
    cnt = _fail_counts[point] = _fail_counts.get(point, 0) + 1
    if cnt >= int(nth or 1):
        code = getattr(errno, err or "EIO")
        raise OSError(code, os.strerror(code))


# --------------------------------------------------------------------------- children

# Every child runs in a process group of its own, led by a tiny supervisor (a Python
# process started with ``start_new_session``). The supervisor
#
# * sets PR_SET_PDEATHSIG, so the kernel signals it when the srastream thread that started
#   it dies (also by SIGKILL), checks that its parent is still the srastream process (the
#   parent may have died before the prctl), and then SIGKILLs its whole process group;
# * starts the program with posix_spawn (SIGPIPE and SIGXFSZ back to their defaults) and
#   waits for it, passing a SIGTERM on to the whole group, and exits like the program did
#   (same exit code, or killed by the same signal, SIGKILL included); before that it
#   SIGKILLs whatever is left in the group.
# * If the supervisor itself is killed by a signal, srastream SIGKILLs the rest of its group
#   when it reaps it (``_Supervised``).
#
# This matters because bioconda's sra-tools start ``vdb-dump``/``fastq-dump`` through a
# driver (``sratools``) that forks the real program (``vdb-dump-orig`` ...) without passing
# on signals or setting PDEATHSIG: killing the driver alone leaves the real program
# running. The group holds both, and ``terminate`` signals the group. ``preexec_fn`` is not
# used: it would run Python code in the forked child of a multi-threaded process, which
# can deadlock before the exec (Python documentation). Costs ~20 ms per child.
_SUPERVISOR = r"""
import ctypes, os, signal, sys
ppid, prog, argv = int(sys.argv[1]), sys.argv[2], sys.argv[3:]
me = os.getpid()
def die(*_):
    os.killpg(me, signal.SIGKILL)
def fwd(*_):
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    try:
        os.killpg(me, signal.SIGTERM)
    finally:
        signal.signal(signal.SIGTERM, fwd)
signal.signal(signal.SIGUSR1, die)
signal.signal(signal.SIGTERM, fwd)
try:
    ctypes.CDLL(None, use_errno=True).prctl(1, signal.SIGUSR1, 0, 0, 0)
except Exception:
    pass
if os.getppid() != ppid:
    die()
try:
    child = os.posix_spawn(prog, argv, os.environ,
                           setsigdef=(signal.SIGPIPE, signal.SIGXFSZ, signal.SIGUSR1, signal.SIGTERM))
except OSError as e:
    sys.stderr.write("srastream: cannot run %s: %s\n" % (prog, e))
    os._exit(127)
null = os.open(os.devnull, os.O_RDWR)
for fd in (0, 1, 2):
    os.dup2(null, fd)
while True:
    try:
        _, status = os.waitpid(child, 0)
        break
    except ChildProcessError:
        status = 0
        break
for d in os.listdir("/proc"):
    if d.isdigit() and int(d) != me:
        try:
            with open("/proc/%s/stat" % d, "rb") as f:
                if int(f.read().rsplit(b")", 1)[1].split()[2]) == me:
                    os.kill(int(d), signal.SIGKILL)
        except (OSError, ValueError, IndexError):
            pass
if os.WIFSIGNALED(status):
    sig = os.WTERMSIG(status)
    try:
        import resource
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))  # no core file of the supervisor itself
    except Exception:
        pass
    if sig not in (signal.SIGKILL, signal.SIGSTOP):  # these cannot be caught: no handler to reset
        try:
            signal.signal(sig, signal.SIG_DFL)
            signal.pthread_sigmask(signal.SIG_UNBLOCK, [sig])
        except (OSError, ValueError):
            pass
    os.kill(me, sig)
    os._exit(128 + sig)
os._exit(os.WEXITSTATUS(status) if os.WIFEXITED(status) else 1)
"""

_children = set()
_children_lock = threading.Lock()


class _Supervised(subprocess.Popen):
    """A child led by the supervisor. If the supervisor itself dies by a signal (e.g. it was
    SIGKILLed from outside), the rest of its process group is SIGKILLed as soon as that is
    noticed (in the same ``poll``/``wait`` that reaps it: the group id cannot be reused while
    the group has members), so that the program does not run on without it."""

    _swept = False

    def poll(self):
        rc = super().poll()
        self._sweep()
        return rc

    def wait(self, timeout=None):
        rc = super().wait(timeout)
        self._sweep()
        return rc

    def _sweep(self):
        if not self._swept and self.returncode is not None and self.returncode < 0:
            self._swept = True
            _killpg(self, signal.SIGKILL)


def describe_exit(rc: int) -> str:
    """'failed with exit code N', or which signal killed the child (a SIGKILL nobody here
    sent is usually the kernel's or the batch system's out-of-memory killer)."""
    if rc is not None and rc < 0:
        try:
            name = signal.Signals(-rc).name
        except ValueError:
            name = "signal %d" % -rc
        return "was killed by signal %d (%s)%s" % (-rc, name, " - out of memory?" if -rc == signal.SIGKILL else "")
    return "failed with exit code %s" % rc


def oom_kills(proc_cgroup="/proc/self/cgroup", root="/sys/fs/cgroup"):
    """How many processes the kernel's out-of-memory killer has killed in our memory cgroup
    (cgroup v1 ``memory.oom_control``, v2 ``memory.events``), or None if that cannot be
    read. Batch systems give each job a cgroup of its own, so an increase while a chunk
    runs means that a process of the job was killed for lack of memory - also where a
    driver program (bioconda's sra-tools) hides how its child ended."""
    try:
        with open(proc_cgroup) as f:
            lines = [ln.rstrip("\n").split(":", 2) for ln in f if ln.count(":") >= 2]
    except OSError:
        return None
    files = [os.path.join(root, "memory", path.lstrip("/"), "memory.oom_control")
             for _, ctrl, path in lines if "memory" in ctrl.split(",")]
    files += [os.path.join(root, path.lstrip("/"), "memory.events") for hid, ctrl, path in lines if hid == "0"]
    for name in files:
        try:
            with open(name) as f:
                for ln in f:
                    k, _, v = ln.partition(" ")
                    if k == "oom_kill":
                        return int(v)
        except (OSError, ValueError):
            continue
    return None


def oom_note(before) -> str:
    """A note for an error message if the out-of-memory killer struck since ``oom_kills()``
    returned ``before``."""
    after = oom_kills()
    if before is None or after is None or after <= before:
        return ""
    return " (the kernel's out-of-memory killer killed %d process%s of this job meanwhile: give it more memory)" % (
        after - before, "" if after - before == 1 else "es")


def popen(cmd, **kw) -> subprocess.Popen:
    """Start a child in a process group of its own, under a supervisor that kills the
    group if we die (Linux), so that a killed srastream should not leave an engine or a scan behind.
    The child is tracked until ``terminate``/``terminate_all`` or until it was waited for."""
    cmd = [str(c) for c in cmd]
    log.debug("run: %s", " ".join(cmd))
    env = kw.get("env")
    path = shutil.which(cmd[0], path=(env or os.environ).get("PATH")) if os.sep not in cmd[0] else cmd[0]
    if not path or not os.access(path, os.X_OK):
        raise SrastreamError("cannot run %s: not found (is it installed and on PATH?)" % cmd[0])
    if sys.platform.startswith("linux"):
        argv = [sys.executable, "-I", "-S", "-c", _SUPERVISOR, str(os.getpid()), path] + cmd
    else:  # pragma: no cover
        argv = [path] + cmd[1:]
    kw["start_new_session"] = True
    with _children_lock:
        for p in [p for p in _children if p.returncode is not None]:
            _children.discard(p)
        try:
            p = _Supervised(argv, **kw)
        except FileNotFoundError as e:  # pragma: no cover
            raise SrastreamError("cannot run %s: %s (is it installed and on PATH?)" % (cmd[0], e)) from e
        _children.add(p)
    return p


def _killpg(p, sig) -> None:
    try:
        os.killpg(p.pid, sig)
    except (ProcessLookupError, PermissionError):
        pass
    except OSError:  # pragma: no cover
        try:
            os.kill(p.pid, sig)
        except OSError:
            pass


class StderrTail(threading.Thread):
    """Drains a child's stderr pipe concurrently (a child blocked on a full stderr pipe
    while we wait for its stdout would deadlock) and keeps the last ``keep`` bytes."""

    def __init__(self, f, keep: int = 64 << 10):
        super().__init__(name="stderr", daemon=True)
        self.f = f
        self.keep = keep
        self.buf = b""
        self.start()

    def run(self):
        set_thread_name("stderr")
        try:
            fd = self.f.fileno()
            while True:
                b = os.read(fd, 1 << 16)
                if not b:
                    break
                self.buf = (self.buf + b)[-self.keep:]
        except (OSError, ValueError):
            pass

    def text(self) -> str:
        self.join()
        try:
            self.f.close()
        except OSError:
            pass
        return self.buf.decode(errors="replace")


def run_capture(cmd, env=None, check=True) -> str:
    oom0 = oom_kills()
    p = popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    try:
        out, err = p.communicate()
    except BaseException:
        terminate([p], grace=1)
        raise
    if check and p.returncode != 0:
        raise SrastreamError("%s %s%s: %s" % (
            os.path.basename(str(cmd[0])), describe_exit(p.returncode), oom_note(oom0),
            err.decode(errors="replace").strip()[-2000:]))
    return out.decode(errors="replace")


INSTALL_HINTS = {
    "fg-sra": "mamba install -c conda-forge -c bioconda fg-sra (or use --engine fastq-dump)",
    "pigz": "mamba install -c conda-forge pigz",
}
_SRA_TOOLS_HINT = "mamba install -c conda-forge -c bioconda sra-tools"


def require_programs(names) -> None:
    """Fail with one message naming every program of ``names`` that is not on PATH."""
    missing = [n for n in names if not shutil.which(n)]
    if missing:
        hints = []
        for n in missing:
            h = INSTALL_HINTS.get(n, _SRA_TOOLS_HINT)
            if h not in hints:
                hints.append(h)
        raise SrastreamError("required program%s not found on PATH: %s (install: %s)" % (
            "s" if len(missing) > 1 else "", ", ".join(missing), "; ".join(hints)))


def terminate(procs, grace=5.0) -> None:
    """SIGTERM the process groups of ``procs`` (children started by ``popen``), SIGKILL
    them after ``grace`` seconds, and reap them."""
    procs = [p for p in procs if p is not None and p.poll() is None]
    for p in procs:
        _killpg(p, signal.SIGTERM)
    deadline = time.time() + grace
    for p in procs:
        try:
            p.wait(max(0.0, deadline - time.time()))
        except subprocess.TimeoutExpired:
            _killpg(p, signal.SIGKILL)
            try:
                p.wait(5)
            except subprocess.TimeoutExpired:  # pragma: no cover - a process in D state
                log.warning("child %d does not exit after SIGKILL", p.pid)
    with _children_lock:
        for p in procs:
            if p.returncode is not None:
                _children.discard(p)


def terminate_all(grace=2.0) -> None:
    """``terminate`` every child started by ``popen`` that is still running (from any
    thread: engines, compressors, layout scans)."""
    with _children_lock:
        procs = list(_children)
    terminate(procs, grace)


def is_exdev(e: OSError) -> bool:
    return e.errno in (errno.EXDEV, errno.EPERM, errno.ENOTSUP, errno.EOPNOTSUPP, errno.EMLINK, errno.ENOSYS)


# --------------------------------------------------------------------------- errors

_OS_HINTS = {
    errno.EACCES: "check the permissions of the path and its parent directories",
    errno.EPERM: "check the permissions of the path and its parent directories",
    errno.EROFS: "the file system is mounted read-only",
    errno.ENOSPC: "the file system is full",
    errno.EDQUOT: "the disk quota is exceeded",
    errno.ENOENT: "a directory on the way does not exist (or was removed while running)",
    errno.ENOTDIR: "a component of the path is a file, not a directory",
    errno.EISDIR: "the path is a directory",
    errno.EEXIST: "the path already exists",
    errno.ENAMETOOLONG: "the path is too long",
}


def describe_oserror(e: OSError) -> str:
    """One line for an OSError (with the path(s) involved) plus a hint."""
    what = e.strerror or str(e)
    paths = [p for p in (e.filename, getattr(e, "filename2", None)) if p is not None]
    msg = "%s: %s" % (what, " -> ".join(map(str, paths))) if paths else what
    hint = _OS_HINTS.get(e.errno)
    return msg + ("; hint: " + hint if hint else "")


# --------------------------------------------------------------------------- locks

LOCK_UNSUPPORTED = {errno.ENOLCK, errno.ENOSYS, errno.EOPNOTSUPP, errno.ENOTSUP, errno.EINVAL}
# owner file of a lock (with or without flock): refreshed every HEARTBEAT s by its holder; a holder on
# another host counts as gone once the file has not changed for STALE_AFTER s
HEARTBEAT = float(os.environ.get("SRASTREAM_LOCK_HEARTBEAT", "5"))
STALE_AFTER = float(os.environ.get("SRASTREAM_LOCK_STALE", "60"))
EXIT_LOCKED = 75  # EX_TEMPFAIL: another srastream holds the lock (or took it over); retry later


def _flock(fd: int, op: int) -> None:
    fake = os.environ.get("SRASTREAM_TEST_FLOCK_ERRNO")  # tests: a file system without flock
    if fake:
        raise OSError(getattr(errno, fake), os.strerror(getattr(errno, fake)))
    fcntl.flock(fd, op)


def _proc_start(pid: int):
    """Start time of a process (clock ticks since boot), to tell a reused pid apart."""
    try:
        with open("/proc/%d/stat" % pid, "rb") as f:
            return int(f.read().rsplit(b")", 1)[1].split()[19])
    except (OSError, ValueError, IndexError):
        return None


def _pid_alive(pid: int, start) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        pass
    if start is not None:
        now = _proc_start(pid)
        if now is not None and now != start:
            return False  # pid reused by another process
    return True


def _read_text(path):
    try:
        with open(path) as f:
            return f.read().strip() or None
    except OSError:
        return None


_HOST_ID = None


def host_identity() -> dict:
    """Host name, boot id and PID namespace of this process: a pid can be checked only by a
    process that shares all three (containers on the same host can share the host name but
    have PID namespaces of their own, e.g. ``apptainer --containall``)."""
    global _HOST_ID
    if _HOST_ID is None:
        try:
            pidns = os.readlink("/proc/self/ns/pid")
        except OSError:
            pidns = None
        host = os.environ.get("SRASTREAM_TEST_HOSTNAME") or socket.gethostname()  # tests: "another host"
        _HOST_ID = {"host": host, "boot_id": _read_text("/proc/sys/kernel/random/boot_id"), "pidns": pidns}
    return dict(_HOST_ID)


def same_host(info) -> bool:
    """Whether the process described by ``info`` (host, boot_id, pidns) runs on this host, in
    this boot and in our PID namespace, so that its pid can be checked here."""
    if not isinstance(info, dict):
        return False
    me = host_identity()
    return all(me[k] is not None and info.get(k) == me[k] for k in ("host", "boot_id", "pidns"))


def process_gone(info) -> bool:
    """True only if the process described by ``info`` (pid, start, host identity) has
    provably exited: it ran here (``same_host``) and its pid is no longer that process."""
    if not same_host(info):
        return False
    try:
        pid = int(info.get("pid", 0))
    except (TypeError, ValueError):
        return False
    return pid > 0 and not _pid_alive(pid, info.get("start"))


def _new_token() -> str:
    return "%d-%d-%s" % (os.getpid(), time.time_ns(), os.urandom(4).hex())


def _host_key() -> str:
    """Short key of ``host_identity()`` (host, boot, PID namespace)."""
    me = host_identity()
    return hashlib.sha1(("%s|%s|%s" % (me["host"], me["boot_id"], me["pidns"])).encode()).hexdigest()[:8]


def _creator_tag() -> str:
    """Names the creator of a temporary or moved-away owner file: pid, process start time and host key, so
    that a lock holder can tell whether that process is gone (``FileLock._remove_leftovers``)."""
    return "%d.%s.%s" % (os.getpid(), _proc_start(os.getpid()), _host_key())


def _creator_gone(tag: str) -> bool:
    """Whether the process named by ``_creator_tag()`` ran here and is gone (or is this process)."""
    try:
        pid, start, key = tag.split(".")[:3]
        pid = int(pid)
        start = None if start == "None" else int(start)
    except ValueError:
        return False
    return key == _host_key() and (pid == os.getpid() or not _pid_alive(pid, start))


class Locked(SrastreamError):
    """Another srastream process holds the lock (exit status ``EXIT_LOCKED``)."""


class LockLost(Locked):
    """Our owner file was removed or replaced by another process."""


class FileLock:
    """Exclusive lock of one srastream process on a directory (STAGING, or a fetch's
    output directory).

    Two parts, both needed to hold it:

    * ``flock`` on ``path`` (the lock file may be removed by the holder at the end, so after
      locking we check that ``path`` is still the file we locked). File systems without
      working ``flock`` (Lustre mounted without ``flock``, NFS without lockd:
      ENOLCK/ENOSYS/EOPNOTSUPP) are logged and skip this part.
    * The owner file ``path + '.owner'``, holding pid, host, boot id, PID namespace,
      process start time, kind of lock and a random token: also for a ``flock`` holder,
      because ``flock`` may work only within a node (Lustre ``localflock``, NFS
      ``local_lock``) or be lost unnoticed, and so that a process for which ``flock``
      fails respects a ``flock`` holder and vice versa.

    The owner file is created complete or not at all (written to a file of its own, then
    hard-linked to the name, which fails if the name exists). Its holder refreshes it every
    ``HEARTBEAT`` (5) seconds and checks that it still holds its token. It is stale if its
    holder runs on this host, in this boot and in our PID namespace and that process is
    gone; for any other holder (whose pid cannot be checked from here) if the file has not
    changed for ``STALE_AFTER`` (60) seconds of our own observation, or for two heartbeats
    while its time stamp is older than that (robust against clock differences between
    hosts). A waiter whose deadline would end before staleness can be decided waits until
    then. A stale file is moved away and the move undone unless it held the token judged
    stale. A holder that finds its file gone or replaced (it was suspended or its file
    system hung for longer than ``STALE_AFTER``, and another process took over) stops:
    ``check()`` raises ``LockLost`` and ``on_lost`` is called from the heartbeat thread.
    What the old holder may still have in flight is the caller's business (``dump``
    continues in fresh files after a take-over).
    """

    def __init__(self, path, what: str, on_lost=None):
        self.path = str(path)
        self.owner_path = self.path + ".owner"
        self.what = what
        self.fd = None
        self.owner = None
        self.kind = None   # 'flock' or 'file' once acquired
        self.token = None  # random, per acquisition (also with flock)
        self.lost = None
        self.on_lost = on_lost
        self._stop = threading.Event()
        self._beat = None

    def identity(self) -> dict:
        """Who holds this lock: process, host identity, kind of lock and token."""
        d = host_identity()
        d.update(pid=os.getpid(), start=_proc_start(os.getpid()), token=self.token, lock=self.kind)
        return d

    # -- acquire
    def acquire(self, wait: float) -> "FileLock":
        """Raises Locked after ``wait`` seconds; FileNotFoundError if the directory vanished."""
        deadline = time.time() + wait
        while True:
            fd = os.open(self.path, os.O_RDWR | os.O_CREAT, 0o644)
            try:
                _flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError as e:
                os.close(fd)
                if e.errno in (errno.EAGAIN, errno.EACCES):
                    if time.time() > deadline:
                        raise Locked("%s is locked by another srastream process" % self.what)
                    time.sleep(0.5)
                    continue
                if e.errno in LOCK_UNSUPPORTED:
                    log.warning("file locking (flock) does not work on the file system of %s (%s); using a lock "
                                "file with process id and host name instead (%s)", self.path,
                                e.strerror or e, self.owner_path)
                    return self._acquire_owner_file(deadline, "file")
                raise SrastreamError("cannot lock %s: %s" % (self.path, describe_oserror(e)))
            if self._is_current(fd):
                # the owner file as well: a flock that works only within a node (or was lost unnoticed) does not
                # see a holder on another node, and a process without flock sees only the owner file
                self.fd = fd
                try:
                    self._acquire_owner_file(deadline, "flock")
                except BaseException:
                    self.fd = None
                    os.close(fd)
                    raise
                if self._is_current(fd):
                    return self
                self.release()  # the lock file was removed while we waited for the owner file: once more
                continue
            os.close(fd)  # the previous holder removed the lock file while we waited

    def _is_current(self, fd: int) -> bool:
        """Whether ``path`` is still the file open as ``fd``."""
        try:
            cur = os.stat(self.path)
            mine = os.fstat(fd)
            return (cur.st_ino, cur.st_dev) == (mine.st_ino, mine.st_dev)
        except FileNotFoundError:
            return False

    def _create_owner_file(self, data: bytes) -> bool:
        """Create the owner file with ``data`` atomically; False if it exists."""
        tmp = "%s.tmp.%s.%s" % (self.owner_path, _creator_tag(), os.urandom(4).hex())
        fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
        try:
            write_all(fd, data)
            os.fsync(fd)
        finally:
            os.close(fd)
        try:
            os.link(tmp, self.owner_path)
            return True
        except FileExistsError:
            return False
        except OSError as e:
            if not is_exdev(e):
                raise
            # no hard links here: O_EXCL create (a reader may see the file empty for a moment;
            # an unreadable file counts as stale only after STALE_AFTER)
            try:
                fd = os.open(self.owner_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
            except FileExistsError:
                return False
            try:
                write_all(fd, data)
                os.fsync(fd)
            finally:
                os.close(fd)
            return True
        finally:
            try:
                os.unlink(tmp)
            except FileNotFoundError:
                pass

    def _acquire_owner_file(self, deadline: float, kind: str) -> "FileLock":
        me = host_identity()
        me.update(pid=os.getpid(), start=_proc_start(os.getpid()), token=_new_token(), lock=kind)
        data = (json.dumps(me) + "\n").encode()
        seen = None  # (identity of the owner file, monotonic time first seen like that)
        extended = False
        while True:
            if self._create_owner_file(data):
                self.owner = me
                self.kind = kind
                self.token = me["token"]
                self._stop = threading.Event()
                self._beat = threading.Thread(target=self._heartbeat, args=(me["token"], self._stop),
                                              name="lock-heartbeat", daemon=True)
                self._beat.start()
                return self
            info = self._read_owner()
            ident = self._owner_ident()
            if ident is None:
                continue  # gone meanwhile: try again
            if seen is None or seen[0] != ident:
                seen = (ident, time.monotonic())
            reason = self._owner_stale(info, ident, time.monotonic() - seen[1])
            if reason:
                self._break_stale(reason, info)
                seen = None
                continue
            if not same_host(info) and not extended:
                # whether a holder whose pid we cannot check is gone can only be decided after
                # watching its file for STALE_AFTER: wait at least that long before giving up
                deadline = max(deadline, time.time() + STALE_AFTER + 2 * HEARTBEAT + 2)
                extended = True
            if time.time() > deadline:
                info = info if isinstance(info, dict) else {}
                raise Locked("%s is locked by another srastream process (pid %s on host %s, lock file %s%s). If no "
                             "srastream runs there any more, delete the lock file." % (
                                 self.what, info.get("pid"), info.get("host"), self.owner_path,
                                 "; flock is not available here" if kind == "file" else ""))
            time.sleep(0.5)

    def _read_owner(self):
        try:
            with open(self.owner_path, "rb") as f:
                return json.loads(f.read().decode())
        except (OSError, ValueError):
            return None

    def _owner_ident(self):
        try:
            st = os.stat(self.owner_path)
        except FileNotFoundError:
            return None
        return (st.st_ino, st.st_dev, st.st_size, st.st_mtime_ns)

    def _owner_stale(self, info, ident, watched: float):
        """Why the owner file is stale, or None. ``watched``: seconds we have seen it unchanged."""
        age = time.time() - ident[3] / 1e9
        if same_host(info):
            try:
                pid = int(info.get("pid", 0))
            except (TypeError, ValueError):
                pid = 0
            if pid <= 0 or not _pid_alive(pid, info.get("start")):
                return "pid %s on this host is not running" % info.get("pid")
            return None
        who = ("holder pid %s on host %s" % (info.get("pid"), info.get("host"))) if isinstance(info, dict) \
            else "unreadable lock file"
        if isinstance(info, dict) and info.get("host") == host_identity()["host"]:
            who += " (another boot or PID namespace)"
        if watched >= STALE_AFTER:
            return "%s: not refreshed for %ds" % (who, watched)
        if isinstance(info, dict) and age > STALE_AFTER and watched >= 2 * HEARTBEAT + 1:
            return "%s: not refreshed for %ds" % (who, age)
        return None

    def _break_stale(self, reason, info):
        grave = "%s.stale.%s.%s" % (self.owner_path, _creator_tag(), os.urandom(4).hex())
        if self._read_owner() != info:
            return  # changed since we judged it: judge again
        try:
            os.rename(self.owner_path, grave)
        except FileNotFoundError:
            return
        try:
            with open(grave, "rb") as f:
                now = json.loads(f.read().decode())
        except (OSError, ValueError):
            now = None
        if now == info:  # the file judged stale (same token, pid, host)
            log.warning("removed stale lock file %s (%s)", self.owner_path, reason)
        else:
            # not the file judged stale (another process broke that one and took the lock
            # meanwhile): give it back. If that fails, a third process holds the name now, and
            # the holder of the file moved away notices at its next heartbeat and stops.
            try:
                os.link(grave, self.owner_path)
            except OSError:
                pass
        try:
            os.unlink(grave)
        except FileNotFoundError:
            pass

    def _heartbeat(self, token, stop):
        while not stop.wait(HEARTBEAT):
            if not self._still_mine(token, stop=stop):
                return
            try:
                os.utime(self.owner_path)
            except OSError:
                pass

    def _still_mine(self, token, notify: bool = True, stop=None) -> bool:
        stop = stop or self._stop  # set once this acquisition is released
        for attempt in range(3):
            info = self._read_owner()
            if isinstance(info, dict) and info.get("token") == token:
                return True
            if info is None and os.path.exists(self.owner_path):
                return True  # unreadable for a moment (NFS): look again at the next heartbeat
            # gone or another's: look again shortly (a process that judged it stale by mistake
            # moves it away and back within moments)
            time.sleep(0.2)
        if self.lost is None and not stop.is_set():
            self.lost = ("lost the lock on %s: its lock file %s was %s (this process was probably suspended or "
                         "the file system did not respond for more than %d s); stopping" % (
                             self.what, self.owner_path,
                             "removed" if info is None else "taken over by pid %s on host %s" % (
                                 info.get("pid"), info.get("host")), STALE_AFTER))
            if not notify:
                pass  # the caller reports it
            elif self.on_lost is not None:
                self.on_lost(self.lost)
            else:
                log.error("%s", self.lost)
        return False

    def check(self, notify: bool = True) -> None:
        """Raise LockLost if the owner file is no longer ours (checked again now).
        ``notify=False``: do not call ``on_lost`` if the loss is noticed here."""
        owner = self.owner
        if owner is not None and self.lost is None:
            self._still_mine(owner["token"], notify)
        if self.lost is not None:
            raise LockLost(self.lost)

    def raise_if_lost(self) -> None:
        """Raise LockLost if the loss of the lock was noticed already (no I/O: cheap enough
        for every write)."""
        if self.lost is not None:
            raise LockLost(self.lost)

    # -- release
    def _remove_leftovers(self) -> None:
        """Temporary and moved-away owner files exist for moments; others were left by a
        killed process (they would keep the directory from being removed): those of a
        process on this host that is gone, and any older than ``STALE_AFTER``."""
        d, base = os.path.split(self.owner_path)
        try:
            names = os.listdir(d or ".")
        except OSError:
            return
        for name in names:
            for kind in (".tmp.", ".stale."):
                if name.startswith(base + kind):
                    p = os.path.join(d, name)
                    try:
                        if time.time() - os.lstat(p).st_ctime > STALE_AFTER or \
                                _creator_gone(name[len(base + kind):]):
                            os.unlink(p)
                    except OSError:
                        pass

    def release(self, unlink: bool = False) -> None:
        """Give the lock up; ``unlink``: also remove the lock files (at the end, while still
        holding the lock: a waiter notices the inode change). Nothing is removed once the
        owner file is no longer ours (the lock was taken over)."""
        mine = False
        if self.owner is not None:
            self._stop.set()
            info = self._read_owner()
            mine = self.lost is None and isinstance(info, dict) and info.get("token") == self.owner["token"]
            if mine:
                if unlink:
                    self._remove_leftovers()
                try:
                    os.unlink(self.owner_path)  # first: a waiter that gets the flock next must not find it
                except FileNotFoundError:
                    pass
            self.owner = None
        if unlink and mine:
            try:
                os.unlink(self.path)
            except FileNotFoundError:
                pass
        if self.fd is not None:
            os.close(self.fd)
            self.fd = None


ABORT = {"reason": None, "code": None}  # why the run was stopped by abort_run


def abort_run(reason=None) -> None:
    """Stop the run from another thread (e.g. the lock heartbeat): kill the children and
    deliver SIGTERM to ourselves; the command line reports ``ABORT['reason']`` instead of
    the signal and exits with ``EXIT_LOCKED``."""
    ABORT["reason"] = reason or "stopped"
    ABORT["code"] = EXIT_LOCKED
    terminate_all(grace=1)
    os.kill(os.getpid(), signal.SIGTERM)
