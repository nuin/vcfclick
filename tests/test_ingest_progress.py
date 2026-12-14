"""Progress lines of `db ingest`: throttling, rate, ETA, worker reports."""

import logging
import queue

import pytest

from ingest import parallel_worker
from ingest.progress import IngestProgress, format_duration


class Clock:
    def __init__(self) -> None:
        self.now = 100.0

    def __call__(self) -> float:
        return self.now


@pytest.mark.parametrize(
    ("seconds", "text"),
    [(0, "0s"), (42.4, "42s"), (185, "3m05s"), (3720, "1h02m"), (-3, "0s")],
)
def test_format_duration(seconds, text):
    assert format_duration(seconds) == text


def test_line_has_count_percentage_rate_and_eta():
    clock = Clock()
    p = IngestProgress("[parallel-ingest]", 1000, clock=clock)
    clock.now += 10
    p.add(250)
    assert p.line() == "250 / 1,000 variants (25%), 25/s, ETA 30s"


def test_line_without_total_has_no_percentage_or_eta():
    clock = Clock()
    p = IngestProgress("[ingest]", None, clock=clock)
    clock.now += 4
    p.add(2000)
    assert p.line() == "2,000 variants, 500/s"


def test_lines_are_throttled_to_the_interval(caplog):
    clock = Clock()
    p = IngestProgress("[parallel-ingest]", 100, interval=5, clock=clock)
    with caplog.at_level(logging.INFO, logger="ingest.progress"):
        for _ in range(10):  # 10 batches 1 s apart: lines at 5 s and 10 s
            clock.now += 1
            p.add(10)
    lines = [r.getMessage() for r in caplog.records]
    assert lines == [
        "[parallel-ingest] 50 / 100 variants (50%), 10/s, ETA 5s",
        "[parallel-ingest] 100 / 100 variants (100%), 10/s, ETA 0s",
    ]


def test_progress_line_never_says_total():
    # The desktop apps take the run summary from the line with "total:".
    clock = Clock()
    p = IngestProgress("[parallel-ingest]", 10, clock=clock)
    clock.now += 1
    p.add(3)
    assert "total:" not in p.line()


def test_worker_reports_each_flushed_batch(tmp_path, tiny_vcf):
    q = queue.Queue()
    parallel_worker.init_progress(q)
    try:
        _, n, n_batches, *_ = parallel_worker._worker(
            (
                "chr1:1-1000000000",
                str(tiny_vcf),
                "t1",
                str(tmp_path),
                [],
                2,
                False,
                True,
                True,
                None,
            )
        )
    finally:
        parallel_worker.init_progress(None)
    sizes = []
    while not q.empty():
        sizes.append(q.get_nowait())
    assert len(sizes) == n_batches
    assert sum(sizes) == n


_UNREAD_QUEUE_SCRIPT = """
import multiprocessing, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, sys.argv[1])
from ingest import parallel_worker

def put_many(n):
    for i in range(n):
        parallel_worker.report_batch(i)
    return n

if __name__ == "__main__":
    ctx = multiprocessing.get_context("spawn")
    q = ctx.Queue()
    with ProcessPoolExecutor(2, mp_context=ctx, initializer=parallel_worker.init_progress, initargs=(q,)) as pool:
        print(sum(pool.map(put_many, [30000, 30000])))
"""


def test_unread_progress_queue_does_not_block_worker_exit(tmp_path):
    # After a failed region or Ctrl-C nobody reads the queue. 60,000
    # unread counts pass the 32,767-item cap on macOS and fill the pipe;
    # the workers must still finish and exit.
    import subprocess
    import sys
    from pathlib import Path

    script = tmp_path / "unread.py"
    script.write_text(_UNREAD_QUEUE_SCRIPT)
    repo = str(Path(__file__).resolve().parents[1])
    out = subprocess.run(
        [sys.executable, str(script), repo],
        capture_output=True,
        text=True,
        timeout=120,
        cwd=tmp_path,
    )
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "60000"
