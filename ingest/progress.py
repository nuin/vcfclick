"""Throttled progress lines with a rate and an ETA for `db ingest`.

Both ingest paths call `IngestProgress.add` once per staged batch. A
line is logged at most every `interval` seconds, so a 3,202-sample VCF,
whose batches hold under 100 variants each, still logs about one line
every 5 s. The desktop apps show the newest `[parallel-ingest]` line as
their status and read the run summary from the line with "total:", so
a progress line never contains "total:".
"""

from __future__ import annotations

import logging
import time
from collections.abc import Callable

log = logging.getLogger(__name__)

DEFAULT_INTERVAL = 5.0


def format_duration(seconds: float) -> str:
    """`42s`, `3m05s` or `1h02m`: the ETA field of a progress line."""
    s = max(0, int(round(seconds)))
    if s < 60:
        return f"{s}s"
    if s < 3600:
        return f"{s // 60}m{s % 60:02d}s"
    return f"{s // 3600}h{s % 3600 // 60:02d}m"


class IngestProgress:
    """Counts staged variants and logs `done / total (pct), rate, ETA`.

    `total` is the record count from the tabix index or the pre-pass;
    None (a plain VCF on the serial path) drops the percentage and ETA.
    The rate is the mean over the run so far, so one slow batch moves
    the ETA little.
    """

    def __init__(
        self,
        prefix: str,
        total: int | None,
        interval: float = DEFAULT_INTERVAL,
        clock: Callable[[], float] = time.monotonic,
    ) -> None:
        self.prefix = prefix
        self.total = total
        self.interval = interval
        self.clock = clock
        self.done = 0
        self.started = clock()
        self._last_logged = self.started

    def add(self, n: int) -> None:
        self.done += n
        now = self.clock()
        if now - self._last_logged >= self.interval:
            self._last_logged = now
            log.info("%s %s", self.prefix, self.line(now))

    def line(self, now: float | None = None) -> str:
        now = self.clock() if now is None else now
        elapsed = max(now - self.started, 1e-9)
        rate = self.done / elapsed
        if self.total:
            pct = min(100.0, 100.0 * self.done / self.total)
            parts = [f"{self.done:,} / {self.total:,} variants ({pct:.0f}%)"]
        else:
            parts = [f"{self.done:,} variants"]
        parts.append(f"{rate:,.0f}/s")
        if self.total and rate > 0:
            remaining = max(self.total - self.done, 0) / rate
            parts.append(f"ETA {format_duration(remaining)}")
        return ", ".join(parts)
