"""chDB backend.

Wraps `chdb.session.Session` with the EmbeddedServer async-load
race retry that previously lived in `storage.db._open_session_with_retry`.
Lazy-imports `chdb` so installations without the `[chdb]` extra can
still run on the DuckDB backend without import errors.

Three guards cover the chDB crash-then-hang described in docs/BACKENDS.md
("Stuck chDB processes"). When a chDB engine thread crashes, chDB's
fatal-signal handler parks it for about 300 s before the process dies
with SIGABRT, so a crash shows up as a 5-minute hang:

- The session loads its tables on one thread (`_SERIAL_LOAD_PARAMS`).
  Parallel table-loader threads corrupt the heap at open on chDB 26.5 /
  macOS 27: 9 of 600 bare opens crashed with the default settings, 0 of
  1,400 with one loader thread.
- An `atexit` handler closes every session this module opened. A session
  left open is torn down by C++ static destructors while its thread pools
  still run (chdb-io/chdb#738, #775). That crash was reproduced only with
  a live Python daemon thread at exit, which the vcfclick CLI does not
  start; the close is a precaution.
- A watchdog child process kills this process (SIGKILL) when a session
  open has not returned after `VCFCLICK_CHDB_OPEN_TIMEOUT` seconds
  (default 60; 0 turns it off). The open holds the GIL, so a Python
  timer thread in this process could not run; the child needs neither
  the GIL nor a signal handler chDB can replace.
"""

from __future__ import annotations

import atexit
import logging
import os
import subprocess
import sys
import time
from pathlib import Path

log = logging.getLogger(__name__)


# Substrings that flag the known chDB EmbeddedServer async-load race
# (a `recursive_mutex` invalid-state failure during session init).
_CHDB_RACE_MARKERS = (
    "BAD_ARGUMENTS",
    "recursive_mutex lock failed",
    "ASYNC_LOAD_WAIT_FAILED",
)

# Backoff schedule. Total worst-case retry cost is ~1.3 s on cold open;
# well under the chDB session-init baseline.
_CHDB_RETRY_DELAYS_S = (0.1, 0.3, 0.9)

# Engine start-up settings passed in the session's connection string.
SERIAL_LOAD_ENV = "VCFCLICK_CHDB_SERIAL_LOAD"
_SERIAL_LOAD_PARAMS = (
    "tables_loader_foreground_pool_size=1&tables_loader_background_pool_size=1"
)

OPEN_TIMEOUT_ENV = "VCFCLICK_CHDB_OPEN_TIMEOUT"
_OPEN_TIMEOUT_DEFAULT_S = 60.0

# The watchdog child waits for EOF on stdin: the parent closes the pipe once
# the open returns, and the kernel closes it if the parent dies. On a timeout
# it prints the message and SIGKILLs the parent. It ignores SIGINT and runs
# in its own session, so a Ctrl-C at the terminal neither kills it nor
# prints its traceback; the parent's death still ends it through EOF.
_WATCHDOG_CODE = """\
import os, select, signal, sys
signal.signal(signal.SIGINT, signal.SIG_IGN)
pid, limit, msg = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
ready, _, _ = select.select([sys.stdin], [], [], limit)
if not ready:
    os.write(2, msg.encode())
    os.kill(pid, signal.SIGKILL)
"""

_open_sessions: list = []
_watchdogs: list[subprocess.Popen] = []


def _close_at_exit() -> None:
    """Close every session `open_session` returned, then reap the
    watchdog children. Runs before interpreter teardown."""
    while _open_sessions:
        close = getattr(_open_sessions.pop(), "close", None)
        if close is None:
            continue
        try:
            close()
        except Exception as exc:  # exit path: report, never raise
            log.warning("[storage] chDB session close at exit failed: %s", exc)
    while _watchdogs:
        try:
            _watchdogs.pop().wait(timeout=2)
        except Exception:
            pass


atexit.register(_close_at_exit)


def connection_string(path: Path) -> str:
    """The chDB connection string for `path`: the path plus the serial
    table-load settings, unless `VCFCLICK_CHDB_SERIAL_LOAD=0`."""
    if os.environ.get(SERIAL_LOAD_ENV, "").strip() == "0":
        return str(path)
    return f"{path}?{_SERIAL_LOAD_PARAMS}"


def open_timeout_s() -> float:
    """Seconds a session open may take before the watchdog kills the
    process; 0 or less turns the watchdog off."""
    raw = os.environ.get(OPEN_TIMEOUT_ENV, "").strip()
    if not raw:
        return _OPEN_TIMEOUT_DEFAULT_S
    try:
        return float(raw)
    except ValueError:
        log.warning(
            "[storage] %s=%r is not a number; using %g s",
            OPEN_TIMEOUT_ENV,
            raw,
            _OPEN_TIMEOUT_DEFAULT_S,
        )
        return _OPEN_TIMEOUT_DEFAULT_S


def _start_open_watchdog(path: Path) -> subprocess.Popen | None:
    limit = open_timeout_s()
    if limit <= 0:
        return None
    msg = (
        f"vcfclick: the chDB engine did not finish opening {path} in "
        f"{limit:g} s, so the process was stopped (SIGKILL). This is a "
        "known chDB start-up crash. Work done before this open completed; "
        "nothing after it ran. Run the command again. "
        f"{OPEN_TIMEOUT_ENV}=0 turns this watchdog off.\n"
    )
    # Output already printed reaches its file before a possible kill.
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.flush()
        except Exception:
            pass
    try:
        child = subprocess.Popen(
            [sys.executable, "-I", "-S", "-c", _WATCHDOG_CODE]
            + [str(os.getpid()), str(limit), msg],
            stdin=subprocess.PIPE,
            stdout=subprocess.DEVNULL,
            start_new_session=True,
        )
    except OSError as exc:
        log.warning("[storage] chDB open watchdog not started: %s", exc)
        return None
    _watchdogs.append(child)
    return child


def _stop_open_watchdog(watchdog: subprocess.Popen | None) -> None:
    if watchdog is None:
        return
    try:
        watchdog.stdin.close()  # EOF: the child exits at once
    except OSError:
        pass
    # Reap it now, so one open leaves no zombie until exit.
    try:
        watchdog.wait(timeout=2)
    except subprocess.TimeoutExpired:
        return  # the atexit handler reaps it
    try:
        _watchdogs.remove(watchdog)
    except ValueError:
        pass


def _open_with_retry(path: Path, session_cls):
    last_exc: Exception | None = None
    for attempt in range(len(_CHDB_RETRY_DELAYS_S) + 1):
        try:
            return session_cls(connection_string(path))
        except Exception as exc:
            msg = str(exc)
            if not any(marker in msg for marker in _CHDB_RACE_MARKERS):
                raise
            last_exc = exc
            if attempt < len(_CHDB_RETRY_DELAYS_S):
                delay = _CHDB_RETRY_DELAYS_S[attempt]
                log.warning(
                    "[storage] chDB session open hit the async-load race "
                    "(attempt %d/%d), retrying in %.1fs",
                    attempt + 1,
                    len(_CHDB_RETRY_DELAYS_S) + 1,
                    delay,
                )
                time.sleep(delay)
    assert last_exc is not None
    raise last_exc


def open_session(path: Path):
    """Open a chDB session, retrying through the known EmbeddedServer
    async-load race, under the open watchdog; the session is closed at
    interpreter exit. Lazy-imports chdb so DuckDB-only installs don't
    error at module-import time.
    """
    try:
        from chdb import session as _session
    except ImportError as e:
        raise RuntimeError(
            "VCFCLICK_BACKEND=chdb requested but chdb is not installed. "
            "Run `pip install vcfclick[chdb]` to add the chDB backend, "
            "or set VCFCLICK_BACKEND=duckdb."
        ) from e

    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)

    watchdog = _start_open_watchdog(path)
    try:
        sess = _open_with_retry(path, _session.Session)
    finally:
        _stop_open_watchdog(watchdog)
    _open_sessions.append(sess)
    return sess
