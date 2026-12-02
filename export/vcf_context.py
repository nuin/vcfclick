"""Typed request and collected metadata shared by the VCF export stages."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

Region = tuple[str, int | None, int | None]
InfoColumn = tuple[str, str, int]
SiteCalls = dict[str, list[Any] | None]  # None: a recorded no-call
FORMAT_PLACEHOLDER = "\x00FMT\x00"
FORMAT_FIELDS = ("GT", "GQ", "DP", "AD", "FT")


class ExportError(ValueError):
    """A user-facing problem with the export request."""


@dataclass(frozen=True)
class ExportRequest:
    db_name: str
    ingest_id: str | None = None
    samples: list[str] | None = None
    regions: list[Region] | None = None
    where: str | None = None
    pass_only: bool = False
    sites_only: bool = False
    absent_as: str = "ref"
    version: str = ""

    def filters(self) -> dict[str, Any]:
        return {
            "regions": self.regions,
            "where": self.where,
            "pass_only": self.pass_only,
            "samples": self.samples,
            "sites_only": self.sites_only,
        }


@dataclass
class ExportContext:
    request: ExportRequest
    ingest_id: str
    samples: list[str]
    keep_ref: bool  # every selected sample has its 0/0 calls stored
    absent_gt: str  # an absent genotype of a sample without stored 0/0 calls
    variant_where: str
    info_cols: list[InfoColumn]
    has_extra: bool
    chrom_stats: list[list[Any]]
    qual_type: str = "Float32"
    missing_recorded: bool = False
    selective: bool = False  # --where, --pass-only or regions narrow the variants
    sample_index: dict[str, int] = field(init=False)
    used_info: dict[str, str] = field(default_factory=dict)
    used_extra: set[str] = field(default_factory=set)
    used_filters: set[str] = field(default_factory=set)
    fmt_seen: set[str] = field(default_factory=set)
    # The selected samples whose 0/0 calls are stored (samples.ref_rows_kept):
    # an absent genotype of one of them is a no-call, whatever absent_gt says.
    ref_kept: frozenset[str] = frozenset()
    absent_by_sample: list[str] = field(init=False)

    def __post_init__(self) -> None:
        self.sample_index = {sample: i for i, sample in enumerate(self.samples)}
        self.absent_by_sample = [
            "./." if s in self.ref_kept else self.absent_gt for s in self.samples
        ]

    @property
    def mixed_ref(self) -> bool:
        """0/0 calls are stored for some selected samples, not all."""
        return bool(self.ref_kept) and not self.keep_ref

    @property
    def select_columns(self) -> list[str]:
        return (
            ["chrom", "pos", "vcf_id", "ref", "alt", "qual", "filter"]
            + [column for column, _, _ in self.info_cols]
            + (["info_extra"] if self.has_extra else [])
        )
