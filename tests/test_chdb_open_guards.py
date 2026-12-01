"""The chDB crash-then-hang guards in `storage._chdb`.

chDB's fatal-signal handler parks a crashed engine thread for about 300 s
before the process aborts (docs/BACKENDS.md, "Stuck chDB processes"). The
guards: one table-loader thread at open, an open watchdog that SIGKILLs a
stuck open, and an atexit close of every session.

The process-level tests stand a fake `chdb.session` module in a fresh
interpreter, so they need no chDB engine and never open one in pytest.
"""

from __future__ import annotations

import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

import storage._chdb as sc

REPO = Path(__file__).resolve().parent.parent

_FAKE_CHDB = """\
import os, sys, time, types
chdb = types.ModuleType("chdb")
chdb_session = types.ModuleType("chdb.session")

class Session:
    def __init__(self, conn_str):
        os.write(1, ("open " + conn_str + "\\n").encode())
        time.sleep(float(os.environ.get("FAKE_OPEN_S", "0")))

    def close(self):
        os.write(1, b"closed\\n")

chdb_session.Session = Session
chdb.session = chdb_session
sys.modules["chdb"] = chdb
sys.modules["chdb.session"] = chdb_session
"""


def _run(tmp_path: Path, body: str, **env: str) -> subprocess.CompletedProcess:
    import os

    full = {**os.environ, **env}
    return subprocess.run(
        [sys.executable, "-c", _FAKE_CHDB + body, str(tmp_path / "db")],
        cwd=REPO,
        env=full,
        capture_output=True,
        text=True,
        timeout=60,
    )


def test_connection_string_loads_tables_on_one_thread(monkeypatch):
    monkeypatch.delenv(sc.SERIAL_LOAD_ENV, raising=False)
    cs = sc.connection_string(Path("/data/dbs/x"))
    assert cs == (
        "/data/dbs/x?tables_loader_foreground_pool_size=1"
        "&tables_loader_background_pool_size=1"
    )


def test_serial_load_env_zero_gives_the_bare_path(monkeypatch):
    monkeypatch.setenv(sc.SERIAL_LOAD_ENV, "0")
    assert sc.connection_string(Path("/data/dbs/x")) == "/data/dbs/x"


@pytest.mark.parametrize(
    ("raw", "expected"),
    [(None, 60.0), ("", 60.0), ("5", 5.0), ("0", 0.0), ("abc", 60.0)],
)
def test_open_timeout_from_env(monkeypatch, raw, expected):
    if raw is None:
        monkeypatch.delenv(sc.OPEN_TIMEOUT_ENV, raising=False)
    else:
        monkeypatch.setenv(sc.OPEN_TIMEOUT_ENV, raw)
    assert sc.open_timeout_s() == expected


def test_timeout_zero_starts_no_watchdog(monkeypatch, tmp_path):
    monkeypatch.setenv(sc.OPEN_TIMEOUT_ENV, "0")
    assert sc._start_open_watchdog(tmp_path) is None


def test_watchdog_kills_a_stuck_open(tmp_path):
    """An open that never returns ends in SIGKILL after the timeout, with
    the message on stderr and earlier stdout already written."""
    t0 = time.monotonic()
    r = _run(
        tmp_path,
        "import sys, storage._chdb as sc\n"
        "print('before open')\n"
        "sc.open_session(sys.argv[1])\n"
        "print('after open')\n",
        VCFCLICK_CHDB_OPEN_TIMEOUT="1",
        FAKE_OPEN_S="30",
    )
    elapsed = time.monotonic() - t0
    assert r.returncode == -signal.SIGKILL, (r.returncode, r.stdout, r.stderr)
    assert elapsed < 20
    assert "before open" in r.stdout
    assert "after open" not in r.stdout
    assert "did not finish opening" in r.stderr
    assert "VCFCLICK_CHDB_OPEN_TIMEOUT=0" in r.stderr


def test_watchdog_stands_down_after_the_open(tmp_path):
    """A process that outlives the timeout after a quick open is not
    killed: closing the pipe ends the watchdog."""
    r = _run(
        tmp_path,
        "import sys, time, storage._chdb as sc\n"
        "sc.open_session(sys.argv[1])\n"
        "time.sleep(2.5)\n"
        "print('done')\n",
        VCFCLICK_CHDB_OPEN_TIMEOUT="1",
    )
    assert r.returncode == 0, r.stderr
    assert "done" in r.stdout
    assert r.stderr == ""


def test_session_is_closed_at_exit(tmp_path):
    """Every session `open_session` returned is closed before the
    interpreter exits, and the exit code is the script's own."""
    r = _run(
        tmp_path,
        "import sys, storage._chdb as sc\n"
        "sc.open_session(sys.argv[1])\n"
        "print('body done', flush=True)\n"
        "sys.exit(3)\n",
    )
    assert r.returncode == 3, r.stderr
    lines = r.stdout.splitlines()
    assert lines[0].startswith("open ") and lines[0].endswith(
        "?tables_loader_foreground_pool_size=1&tables_loader_background_pool_size=1"
    )
    assert lines[1:] == ["body done", "closed"]


def test_watchdog_survives_ctrl_c(tmp_path):
    """A terminal Ctrl-C (SIGINT to the whole process group) leaves the
    watchdog running and silent, so it still kills an open that ignores
    the interrupt."""
    import os

    proc = subprocess.Popen(
        [
            sys.executable,
            "-c",
            _FAKE_CHDB + "import signal, sys, storage._chdb as sc\n"
            # A Python handler, unlike SIG_IGN, is not inherited by the
            # watchdog child, so the child sees the default SIGINT.
            "signal.signal(signal.SIGINT, lambda *a: None)\n"
            "sc.open_session(sys.argv[1])\n"
            "print('after open', flush=True)\n",
            str(tmp_path / "db"),
        ],
        cwd=REPO,
        env={**os.environ, "VCFCLICK_CHDB_OPEN_TIMEOUT": "2", "FAKE_OPEN_S": "30"},
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=True,
    )
    try:
        assert proc.stdout.readline().startswith("open ")
        os.killpg(proc.pid, signal.SIGINT)
        out, err = proc.communicate(timeout=25)
    finally:
        if proc.poll() is None:
            proc.kill()
    assert proc.returncode == -signal.SIGKILL, (proc.returncode, out, err)
    assert "after open" not in out
    assert "KeyboardInterrupt" not in err
    assert "did not finish opening" in err


def test_watchdog_is_reaped_after_the_open(monkeypatch, tmp_path):
    """Stopping the watchdog waits for the child, so no zombie stays
    behind until exit."""
    monkeypatch.setenv(sc.OPEN_TIMEOUT_ENV, "30")
    child = sc._start_open_watchdog(tmp_path)
    assert child is not None and child in sc._watchdogs
    sc._stop_open_watchdog(child)
    assert child.returncode == 0
    assert child not in sc._watchdogs


def test_real_chdb_session_loads_tables_on_one_thread(vcfclick_home, run_python):
    """chDB applies the connection-string settings: the engine reports a
    table-loader pool of 1, and the bare path keeps its default of 0."""
    pytest.importorskip("chdb")
    code = (
        "import sys, storage._chdb as sc\n"
        "s = sc.open_session(sys.argv[1])\n"
        'print(s.query("SELECT value FROM system.server_settings WHERE name '
        "LIKE 'tables_loader_%_pool_size' ORDER BY name\", 'TSV'))\n"
    )
    serial = run_python(vcfclick_home, code, str(vcfclick_home / "a"))
    assert serial.split() == ["1", "1"]
    bare = run_python(
        vcfclick_home, code, str(vcfclick_home / "b"), VCFCLICK_CHDB_SERIAL_LOAD="0"
    )
    assert bare.split() == ["0", "0"]
