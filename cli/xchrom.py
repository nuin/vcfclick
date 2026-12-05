"""chrX regions: non-PAR, PAR and the build that decides between them.

Pure (no click, no session): the intervals, the build rule and the SQL
predicate built from them. `npx_intervals(build)` is the only definition of
hemizygous territory in vcfclick; everything else on chrX is PAR and is
treated like an autosome.

    GRCh38   PAR1 10,001-2,781,479      PAR2 155,701,383-156,030,895
    GRCh37   PAR1 60,001-2,699,520      PAR2 154,931,044-155,260,560
    CHM13    PAR1 1-2,394,410           PAR2 153,925,835-154,259,566

CHM13 is T2T-CHM13v2.0 (GCA_009914755.4, chrX 154,259,566 bp); its PAR
coordinates are the T2T/UCSC `chm13v2.0_PAR.bed` ones, chrY PAR1 1-2,458,320
and PAR2 62,122,810-62,460,029 (vcfclick reads chrX only; chrY is listed for
reference in `CHM13_CHRY_PAR`).

The build is never assumed. A chrX POS above 155,270,560 (the GRCh37 chrX
length) proves GRCh38; otherwise it is `unknown`, and the two bands where
the builds disagree (`AMBIGUOUS_BAND`) are left unclassified: excluded from
the X-linked model and from the X guard, and counted. CHM13 is never
detected: its chrX (154,259,566) is shorter than GRCh37's, so its data reads
as `unknown` unless `--build CHM13` is given. An explicit CHM13 with a chrX
POS above 154,259,566 is a build conflict, as GRCh37 is above 155,270,560.

Classification is by POS: an indel that straddles a PAR edge is classified
by its start.
"""

from __future__ import annotations

from storage.contigs import PAR_NAMES
from storage.contigs import X_NAMES as X_NAMES

GRCH37, GRCH38, CHM13, UNKNOWN = "GRCh37", "GRCh38", "CHM13", "unknown"
BUILDS: tuple[str, ...] = (GRCH37, GRCH38, CHM13)
BUILD_CHOICES: tuple[str, ...] = ("auto", GRCH37, GRCH38, CHM13)

# The GRCh37 chrX length. A position above it exists only on GRCh38.
GRCH37_CHRX_LENGTH = 155_270_560
# The chrX length of the builds that a longer chrX contradicts when the build
# is given explicitly (GRCh38 is the longest: no position contradicts it).
CHRX_LENGTH: dict[str, int] = {GRCH37: GRCH37_CHRX_LENGTH, CHM13: 154_259_566}

Intervals = tuple[tuple[int, int], ...]

# Closed intervals of non-PAR X (NPX), where a male is hemizygous.
NPX_INTERVALS: dict[str, Intervals] = {
    GRCH38: ((2_781_480, 155_701_382),),
    GRCH37: ((2_699_521, 154_931_043), (155_260_561, 155_270_560)),
    # PAR1 1-2,394,410 and PAR2 153,925,835-154,259,566 (chrX 154,259,566)
    CHM13: ((2_394_411, 153_925_834),),
    # the intersection of the two builds' NPX
    UNKNOWN: ((2_781_480, 154_931_043), (155_260_561, 155_701_382)),
}

# Where the builds disagree: NPX on one, PAR on the other. Only an unknown
# build has them.
AMBIGUOUS_BAND: dict[str, Intervals] = {
    GRCH38: (),
    GRCH37: (),
    CHM13: (),
    UNKNOWN: ((2_699_521, 2_781_479), (154_931_044, 155_260_560)),
}

# CHM13v2.0 chrY PAR (closed): kept for reference, vcfclick does not use chrY.
CHM13_CHRY_PAR: Intervals = ((1, 2_458_320), (62_122_810, 62_460_029))

# Sex contigs vcfclick does not interpret: the PAR given as a contig of its
# own (storage.contigs.PAR_NAMES). Data on them is not X data.
UNSUPPORTED_SEX_CONTIGS: tuple[str, ...] = PAR_NAMES


def conflict_text(build: str) -> str:
    """Why an explicit `build` contradicts chrX data (see `resolve_build`)."""
    return (
        f"--build {build}, but chrX has positions beyond the {build} chrX "
        f"length ({CHRX_LENGTH[build]:,})"
    )


def npx_intervals(build: str) -> Intervals:
    return NPX_INTERVALS[build]


def ambiguous_band(build: str) -> Intervals:
    return AMBIGUOUS_BAND[build]


def _inside(pos: int, intervals: Intervals) -> bool:
    return any(lo <= pos <= hi for lo, hi in intervals)


def region(chrom: str, pos: int, build: str) -> str:
    """`npx`, `par`, `ambiguous` (an unknown build's bands) or `other` (not
    chrX)."""
    if chrom not in X_NAMES:
        return "other"
    if _inside(pos, NPX_INTERVALS[build]):
        return "npx"
    if _inside(pos, AMBIGUOUS_BAND[build]):
        return "ambiguous"
    return "par"


def is_npx(chrom: str, pos: int, build: str) -> bool:
    return region(chrom, pos, build) == "npx"


def is_hemizygous(sex: str | None, chrom: str, pos: int, build: str) -> bool:
    """Is a call of a person of this sex at (chrom, pos) haploid? True only
    for a male on sure non-PAR X."""
    return sex == "male" and is_npx(chrom, pos, build)


def resolve_build(option: str, max_x_pos: int | None) -> tuple[str, str, bool]:
    """(build, build_source, conflict) from the `--build` option and the
    largest chrX position in the data.

    An explicit build is taken as given (source `option`); GRCh37 or CHM13
    with a position above its chrX length (`CHRX_LENGTH`) is a conflict. `auto` resolves to
    GRCh38 (source `data`) when such a position exists, else `unknown`."""
    beyond_37 = max_x_pos is not None and int(max_x_pos) > GRCH37_CHRX_LENGTH
    if option in BUILDS:
        limit = CHRX_LENGTH.get(option)
        conflict = (
            limit is not None and max_x_pos is not None and int(max_x_pos) > limit
        )
        return option, "option", conflict
    if option != "auto":
        raise ValueError(f"unknown build {option!r}")
    if beyond_37:
        return GRCH38, "data", False
    return UNKNOWN, "unknown", False


def npx_sql(build: str, *, chrom: str = "chrom", pos: str = "pos") -> str:
    """SQL boolean: (chrom, pos) is sure non-PAR X under `build`."""
    from storage.sql import chrom_in_sql, in_intervals_sql

    return (
        f"({chrom_in_sql(chrom, X_NAMES)} AND "
        f"{in_intervals_sql(pos, NPX_INTERVALS[build])})"
    )


def band_sql(build: str, *, chrom: str = "chrom", pos: str = "pos") -> str:
    """SQL boolean: (chrom, pos) lies in an ambiguous band of `build`."""
    from storage.sql import chrom_in_sql, in_intervals_sql

    return (
        f"({chrom_in_sql(chrom, X_NAMES)} AND "
        f"{in_intervals_sql(pos, AMBIGUOUS_BAND[build])})"
    )
