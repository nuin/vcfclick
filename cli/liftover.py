"""`vcfclick liftover`: a GRCh37 VCF to GRCh38, offline, through a UCSC
chain file the user supplies and an indexed GRCh38 FASTA.

    vcfclick liftover case.vcf.gz --chain hg19ToHg38.over.chain.gz \\
        --fasta GRCh38.fa -o ~/lifted/case.grch38.vcf.gz

Stdout and stderr carry totals and reasons only; the rejected records go
only to --reject. No network call. See docs/LIFTOVER.md. Logic:
ingest/liftover.py (the chain and the lift), ingest/liftover_vcf.py (the
VCF).
"""

from __future__ import annotations

import contextlib
import os
from pathlib import Path

import click

from cli.main import cli

_FILE = click.Path(exists=True, dir_okay=False, path_type=Path)
_OUT = click.Path(dir_okay=False, path_type=Path)


def guard_checkout(path: Path, force: bool, flag: str) -> None:
    """Refuse a `path` inside a git checkout unless `force`."""
    from benchmark.emedgene.run import checkout_of

    if force:
        return
    root = checkout_of(path)
    if root is not None:
        raise click.UsageError(
            f"{flag} {path} is inside the git checkout {root}: a lifted VCF "
            "holds case data and must not be committed. Write it outside the "
            "checkout, or pass --force"
        )


def load_reference(fasta: Path):
    """(fetch, {contig key: length}) of an indexed FASTA (pyfaidx)."""
    from benchmark.reference import Reference
    from ingest.liftover_vcf import target_contigs

    try:
        ref = Reference(fasta)
    except ImportError:
        raise click.ClickException(
            "--fasta needs pyfaidx (pip install 'vcfclick[benchmark]')"
        ) from None
    except Exception:  # noqa: BLE001 - pyfaidx raises its own error types
        raise click.ClickException(
            "--fasta cannot be read as an indexed FASTA (samtools faidx it)"
        ) from None
    return ref.fetch, target_contigs(sorted(ref.contigs), ref.contig_len)


@contextlib.contextmanager
def private_files():
    """Every file created inside is owner-only (umask 077, children too)."""
    old = os.umask(0o077)
    try:
        yield
    finally:
        os.umask(old)


@cli.command(name="liftover")
@click.argument("vcf", type=_FILE)
@click.option(
    "--chain",
    type=_FILE,
    required=True,
    help="UCSC chain file, GRCh37 to GRCh38 (hg19ToHg38.over.chain[.gz]).",
)
@click.option(
    "--fasta",
    type=_FILE,
    required=True,
    help="Indexed GRCh38 FASTA: the REF check and the minus-strand anchors.",
)
@click.option(
    "-o",
    "--out",
    type=_OUT,
    required=True,
    help="The lifted VCF (.vcf.gz: bgzipped, sorted, tabix-indexed).",
)
@click.option(
    "--reject",
    type=_OUT,
    default=None,
    help="Also write the records that did not lift (.vcf.gz, GRCh37, INFO "
    "LIFTOVER_REJECT names the reason). Holds case data.",
)
@click.option(
    "--assume-grch37",
    is_flag=True,
    help="Lift an input whose ##contig lengths name no build.",
)
@click.option("--force", is_flag=True, help="Write inside a git checkout.")
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
    help="Stdout: totals as text, or the JSON summary.",
)
def liftover_cmd(
    vcf: Path,
    chain: Path,
    fasta: Path,
    out: Path,
    reject: Path | None,
    assume_grch37: bool,
    force: bool,
    out_format: str,
) -> None:
    """Lift a GRCh37 VCF to GRCh38. A record lifts when every base it needs
    lies in one ungapped block of one chain and its REF equals the GRCh38
    FASTA there; minus-strand records are reverse-complemented and
    re-anchored. INFO and FORMAT are not edited (bcftools sort re-prints
    numbers: 0.10 as 0.1). Multi-allelic input is refused (bcftools norm
    -m - first). Prints totals per reason only."""
    from ingest.liftover import ChainError, LiftError, load_chain
    from ingest.liftover_vcf import dumps, lift_vcf_file

    # one resolved path for the guard and the write
    out = out.expanduser().resolve()
    reject = reject.expanduser().resolve() if reject is not None else None
    for flag, p in (("-o", out), ("--reject", reject)):
        if p is None:
            continue
        if not p.name.endswith(".gz"):
            raise click.UsageError(f"{flag} must end in .gz (bgzipped VCF)")
        if not p.parent.is_dir():
            raise click.UsageError(f"{flag}: the directory {p.parent} does not exist")
        if p == vcf.resolve():
            raise click.UsageError(f"{flag} is the input VCF")
        guard_checkout(p, force, flag)
    if reject is not None and reject == out:
        raise click.UsageError("--reject and -o are the same file")
    try:
        chain_file = load_chain(chain)
    except ChainError as e:
        raise click.ClickException(str(e)) from None
    fetch, target = load_reference(fasta)
    if not target:
        raise click.ClickException(
            "--fasta holds no primary GRCh38 contig (chr1..chr22, chrX, chrY, chrM)"
        )
    from cli.benchmark_emedgene import _exit_on_signal

    try:
        # SIGTERM / SIGHUP raise SystemExit: the work directory (a plaintext
        # copy of the case) is removed by lift_vcf_file's `finally`
        with private_files(), _exit_on_signal(True):
            summary = lift_vcf_file(
                vcf,
                out,
                chain_file,
                fetch,
                target,
                reject=reject,
                assume_grch37=assume_grch37,
                warn=lambda m: click.echo(f"liftover: warning: {m}", err=True),
            )
    except LiftError as e:
        raise click.ClickException(str(e)) from None
    if out_format == "json":
        click.echo(dumps(summary.doc()), nl=False)
        return
    for line in summary.text():
        click.echo(line)
    click.echo(f"chain sha256 {summary.chain_sha256}")
