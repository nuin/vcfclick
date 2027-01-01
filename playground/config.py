"""Configuration for the hosted vcfclick playground."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path


def _env_int(name: str, default: int, *, minimum: int = 1) -> int:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return default
    try:
        return max(minimum, int(raw))
    except ValueError:
        return default


def _env_csv(name: str) -> tuple[str, ...]:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return ()
    return tuple(part.strip().rstrip("/") for part in raw.split(",") if part.strip())


@dataclass(frozen=True)
class PlaygroundConfig:
    """Runtime settings for the hosted playground server."""

    data_dir: Path
    annotations_db: Path | None
    max_upload_mb: int
    session_ttl_minutes: int
    max_sessions: int
    rate_limit_per_min: int
    allowed_origins: tuple[str, ...]
    public_url: str

    @property
    def vcfclick_home(self) -> Path:
        return self.data_dir / "vcfclick_home"

    @property
    def templates_dir(self) -> Path:
        return self.data_dir / "templates"

    @property
    def uploads_dir(self) -> Path:
        return self.data_dir / "uploads"

    @property
    def seed_annotations_path(self) -> Path:
        return self.data_dir / "seed_annotations.duckdb"

    @property
    def effective_annotations_db(self) -> Path:
        if self.annotations_db is not None and self.annotations_db.exists():
            return self.annotations_db
        return self.seed_annotations_path

    @property
    def max_upload_bytes(self) -> int:
        return self.max_upload_mb * 1024 * 1024

    @property
    def session_ttl_seconds(self) -> int:
        return self.session_ttl_minutes * 60

    @classmethod
    def from_env(cls) -> PlaygroundConfig:
        data_dir = Path(
            os.environ.get("PLAYGROUND_DATA_DIR", "/tmp/vcfclick-playground")
        ).resolve()
        ann_env = os.environ.get("PLAYGROUND_ANNOTATIONS_DB", "").strip()
        ann_path = Path(ann_env).resolve() if ann_env else None
        return cls(
            data_dir=data_dir,
            annotations_db=ann_path,
            max_upload_mb=_env_int("PLAYGROUND_MAX_UPLOAD_MB", 25, minimum=1),
            session_ttl_minutes=_env_int(
                "PLAYGROUND_SESSION_TTL_MIN", 120, minimum=1
            ),
            max_sessions=_env_int("PLAYGROUND_MAX_SESSIONS", 40, minimum=1),
            rate_limit_per_min=_env_int(
                "PLAYGROUND_RATE_LIMIT_PER_MIN", 12, minimum=1
            ),
            allowed_origins=_env_csv("PLAYGROUND_ALLOWED_ORIGINS"),
            public_url=os.environ.get("PLAYGROUND_PUBLIC_URL", "").strip().rstrip("/"),
        )
