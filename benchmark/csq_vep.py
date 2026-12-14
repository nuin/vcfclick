"""Compare `db ingest --csq-gff` consequences with a VEP truth table.

Validation helper for milestone M1; CI runs `compare` on the committed
subset in tests/fixtures/csq_vep (tests/test_csq_vep_agreement.py). `main`
ingests a VCF with
`vcfclick db ingest --csq-gff GFF3 --fasta FASTA` into a temporary
VCFCLICK_HOME, reads the BCSQ rows of each truth transcript with
`db query --format JSON`, and compares, per truth row:

  - the worst SO term of the transcript's entries (`consequence` arrays
    merged, ranked with `ingest.consequence_terms.worst_term`);
  - the protein change. The stored `hgvsp` column is NULL for BCSQ, so the
    BCSQ amino_acid_change field (kept in `info_extra['BCSQ']`) is spelled
    the HGVS way by `bcsq_hgvsp` and VEP's HGVSp is trimmed by
    `normalise_vep_hgvsp`; see those functions for every rule applied.

The truth table is a TSV with columns chrom, pos, ref, alt,
transcript_id, worst_so_term, hgvsp: one row per variant and MANE Select
transcript where VEP reports a coding or splice term (see
docs/CONSEQUENCES.md, "Agreement with VEP").

Environment:
  CSQ_VEP_TRUTH   the truth TSV (required)
  CSQ_VEP_VCF     the normalised VCF to ingest (required)
  CSQ_VEP_GFF     GFF3 for --csq-gff (required)
  CSQ_VEP_FASTA   FASTA for --fasta (required)
  CSQ_VEP_OUT     write the per-row comparison TSV here (optional)
  VCFCLICK_BIN    the vcfclick entry point (default: vcfclick on PATH)

Exit status 1 when the term agreement is below CSQ_VEP_MIN_TERM (default
98) or the protein agreement below CSQ_VEP_MIN_HGVSP (default 97). The
term agreement counts only rows whose VEP term bcftools csq can write
(VEP_ONLY_TERMS are left out and listed by term in `vep_only_terms`).

Usage:
    CSQ_VEP_TRUTH=truth.tsv CSQ_VEP_VCF=x.vcf.gz CSQ_VEP_GFF=g.gff3.gz \\
    CSQ_VEP_FASTA=ref.fa.gz uv run python -m benchmark.csq_vep
"""

from __future__ import annotations

import csv
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import Counter
from urllib.parse import unquote

from ingest.consequence_terms import worst_term

AA3 = {
    "A": "Ala",
    "R": "Arg",
    "N": "Asn",
    "D": "Asp",
    "C": "Cys",
    "Q": "Gln",
    "E": "Glu",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "L": "Leu",
    "K": "Lys",
    "M": "Met",
    "F": "Phe",
    "P": "Pro",
    "S": "Ser",
    "T": "Thr",
    "W": "Trp",
    "Y": "Tyr",
    "V": "Val",
    "U": "Sec",
    "O": "Pyl",
    "X": "Xaa",
    "*": "Ter",
}

_BCSQ_AA = re.compile(r"^(\d+)([A-Z*]+)(?:>(\d+)([A-Z*]+))?$")


def normalise_vep_hgvsp(value: str | None) -> str | None:
    """VEP's HGVSp without the protein id, URL-decoding and `p.(...)`
    brackets: `ENSP..:p.Trp320Arg` gives `p.Trp320Arg`. Empty is None."""
    if not value:
        return None
    text = unquote(value.strip())
    text = text.split(":", 1)[1] if ":" in text else text
    if text.startswith("p.(") and text.endswith(")"):
        text = "p." + text[3:-1]
    return text or None


def _aa(seq: str) -> str:
    return "".join(AA3.get(c, c) for c in seq)


def bcsq_hgvsp(change: str | None, frameshift: bool = False) -> str | None:
    """The BCSQ amino_acid_change field in VEP's HGVS spelling.

    Rules, each a notation change only (no sequence is looked up):
      125A                 -> p.Ala125=          (synonymous)
      320W>320R            -> p.Trp320Arg        (one residue changed)
      163G>163*            -> p.Gly163Ter        ('*' is Ter)
      108EF..*>108VS..K*   -> p.Glu108ValfsTer21 (`frameshift`: first
                              changed residue, Ter counted from it)
      250QQ>250Q           -> p.Gln251del        (common prefix and suffix
      30REAAPRGR>30R       -> p.Glu31_Arg37del    trimmed; no 3' shift)
      646A>646AKSPEKA      -> p.Ala646_?647insLysSerProGluLysAla
      412N>412TPMN         -> p.?411_Asn412insThrProMet
    BCSQ names only the residues it changed, so a flank it does not give
    is `?`. An insertion then never matches VEP's `X_Yins` or `dup`, and a
    deletion in a repeat keeps bcftools' 5' position where VEP shifts it
    3'; both are reported as discordant, not guessed.
    """
    if not change or change == "-":
        return None
    m = _BCSQ_AA.match(change.strip())
    if not m:
        return None
    pos, ref, alt_pos, alt = int(m[1]), m[2], m[3], m[4]
    if alt_pos is None:
        return f"p.{_aa(ref[0])}{pos}="
    if frameshift and "*" in alt:
        i = 0
        while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
            i += 1
        n = alt.index("*", i) - i + 1
        return f"p.{_aa(ref[i])}{pos + i}{_aa(alt[i])}fsTer{n}"
    if len(ref) == len(alt) == 1:
        return f"p.{_aa(ref)}{pos}{_aa(alt)}"
    # Trim the shared prefix, then the shared suffix.
    p = 0
    while p < min(len(ref), len(alt)) and ref[p] == alt[p]:
        p += 1
    s = 0
    while s < min(len(ref), len(alt)) - p and ref[-1 - s] == alt[-1 - s]:
        s += 1
    r, a = ref[p : len(ref) - s], alt[p : len(alt) - s]
    start = pos + p
    if r and not a:
        if len(r) == 1:
            return f"p.{_aa(r)}{start}del"
        return f"p.{_aa(r[0])}{start}_{_aa(r[-1])}{start + len(r) - 1}del"
    if a and not r:
        before = _aa(ref[p - 1]) if p else "?"
        after = _aa(ref[p]) if p < len(ref) else "?"
        return f"p.{before}{start - 1}_{after}{start}ins{_aa(a)}"
    if len(r) == 1:
        return f"p.{_aa(r)}{start}delins{_aa(a)}"
    return f"p.{_aa(r[0])}{start}_{_aa(r[-1])}{start + len(r) - 1}delins{_aa(a)}"


def read_truth(path: str) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _vcfclick(bin_: str, home: str, *args: str) -> str:
    env = {**os.environ, "VCFCLICK_HOME": home}
    r = subprocess.run([bin_, *args], env=env, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"vcfclick {' '.join(args[:2])} failed:\n{r.stderr[-2000:]}")
    return r.stdout


BCSQ_SQL = (
    "SELECT c.chrom AS chrom, c.pos AS pos, c.ref AS ref, c.alt AS alt, "
    "c.feature_id AS feature_id, c.canonical AS canonical, c.hgvsp AS hgvsp, "
    "c.consequence AS consequence, c.worst_consequence AS worst, "
    "v.info_extra['BCSQ'] AS bcsq "
    "FROM consequences c JOIN variants v ON v.ingest_id = c.ingest_id "
    "AND v.chrom = c.chrom AND v.pos = c.pos AND v.ref = c.ref AND v.alt = c.alt "
    "WHERE c.source = 'BCSQ'"
)


def ingest_and_query(vcf: str, gff: str, fasta: str, bin_: str) -> list[dict]:
    with tempfile.TemporaryDirectory(prefix="csq-vep-") as home:
        _vcfclick(bin_, home, "db", "create", "cmp")
        _vcfclick(
            bin_, home, "db", "ingest", "cmp", vcf, "--csq-gff", gff, "--fasta", fasta
        )
        out = _vcfclick(bin_, home, "db", "query", "cmp", BCSQ_SQL, "--format", "JSON")
    return json.loads(out)["data"]


def bcsq_change(raw: str | None, transcript: str) -> str | None:
    """The amino_acid_change field of the first BCSQ entry on `transcript`."""
    for entry in (raw or "").split(","):
        parts = entry.split("|")
        if len(parts) > 5 and parts[2] == transcript and parts[5] not in ("", "-"):
            return parts[5]
    return None


def compare(truth: list[dict], rows: list[dict]) -> list[dict]:
    """One result per truth row: the terms and protein change on each side."""
    by_key: dict[tuple, list[dict]] = {}
    for r in rows:
        key = (r["chrom"], int(r["pos"]), r["ref"], r["alt"])
        by_key.setdefault(key, []).append(r)
    results = []
    for t in truth:
        key = (t["chrom"], int(t["pos"]), t["ref"], t["alt"])
        tx = t["transcript_id"]
        entries = [r for r in by_key.get(key, []) if r["feature_id"] == tx]
        terms = [term for r in entries for term in r["consequence"]]
        # The stored worst term of the transcript's row; more than one row
        # per transcript would make the documented MANE query ambiguous.
        ours = entries[0]["worst"] if len(entries) == 1 else None
        if len(entries) > 1:
            ours = worst_term(terms)
        raw = entries[0]["bcsq"] if entries else None
        change = bcsq_change(raw, tx)
        vep_p = normalise_vep_hgvsp(t["hgvsp"])
        our_p = bcsq_hgvsp(change, "frameshift_variant" in terms)
        results.append(
            {
                **{k: t[k] for k in ("chrom", "pos", "ref", "alt", "transcript_id")},
                "vep_term": t["worst_so_term"],
                "vcfclick_term": ours or "",
                "vcfclick_terms": "&".join(terms),
                "n_rows": len(entries),
                "canonical": ",".join(str(r["canonical"]) for r in entries),
                "term_agree": ours == t["worst_so_term"],
                "vep_hgvsp": vep_p or "",
                "bcsq_change": change or "",
                "vcfclick_hgvsp": our_p or "",
                "stored_hgvsp": next((r["hgvsp"] for r in entries if r["hgvsp"]), ""),
                "hgvsp_agree": None if vep_p is None else our_p == vep_p,
            }
        )
    return results


# The truth's coding and splice terms (VEP's ranks down to
# coding_sequence_variant, without the feature and amplification terms).
CODING_OR_SPLICE = frozenset(
    {
        "splice_acceptor_variant",
        "splice_donor_variant",
        "stop_gained",
        "frameshift_variant",
        "stop_lost",
        "start_lost",
        "inframe_insertion",
        "inframe_deletion",
        "missense_variant",
        "protein_altering_variant",
        "splice_donor_5th_base_variant",
        "splice_region_variant",
        "splice_donor_region_variant",
        "splice_polypyrimidine_tract_variant",
        "incomplete_terminal_codon_variant",
        "start_retained_variant",
        "stop_retained_variant",
        "synonymous_variant",
        "coding_sequence_variant",
    }
)


# VEP terms bcftools csq has no name for. Its term list (`csq_strings`
# in samtools/bcftools csq.c; mapped to SO in ingest.consequence_terms
# .BCSQ_TERMS) has intron, splice_acceptor, splice_donor, splice_region,
# stop_lost, stop_gained, start_lost, stop_retained, missense, synonymous,
# frameshift, inframe_insertion, inframe_deletion, inframe_altering,
# start_retained, 5_prime_utr, 3_prime_utr, non_coding, coding_sequence,
# feature_elongation, feature_truncation. A truth row with one of the
# terms below can never agree, so it is left out of the term agreement
# and counted apart.
VEP_ONLY_TERMS = frozenset(
    {
        "splice_polypyrimidine_tract_variant",
        "splice_donor_region_variant",
        "splice_donor_5th_base_variant",
        "incomplete_terminal_codon_variant",
    }
)


def extra_rows(truth: list[dict], rows: list[dict]) -> list[tuple]:
    """MANE Select rows with a coding or splice term at a site and
    transcript the truth does not list (vcfclick calls, VEP does not)."""
    keys = {
        (t["chrom"], int(t["pos"]), t["ref"], t["alt"], t["transcript_id"])
        for t in truth
    }
    out = set()
    for r in rows:
        key = (r["chrom"], int(r["pos"]), r["ref"], r["alt"], r["feature_id"])
        if r["canonical"] == 1 and set(r["consequence"]) & CODING_OR_SPLICE:
            if key not in keys:
                out.add(key)
    return sorted(out)


def summary(results: list[dict], extra: list[tuple] = ()) -> dict:
    n = len(results)
    shared = [r for r in results if r["vep_term"] not in VEP_ONLY_TERMS]
    term_ok = sum(r["term_agree"] for r in shared)
    with_p = [r for r in results if r["hgvsp_agree"] is not None]
    p_ok = sum(r["hgvsp_agree"] for r in with_p)
    classes = Counter(
        f"{r['vep_term']} -> {r['vcfclick_term'] or '(no entry)'}"
        for r in shared
        if not r["term_agree"]
    )
    vep_only = Counter(
        r["vep_term"] for r in results if r["vep_term"] in VEP_ONLY_TERMS
    )
    p_classes = Counter(r["vep_term"] for r in with_p if not r["hgvsp_agree"])
    return {
        "n_compared": n,
        "n_shared_term": len(shared),
        "term_agree": term_ok,
        "term_pct": round(100 * term_ok / len(shared), 2) if shared else 0.0,
        "n_vep_only_term": n - len(shared),
        "vep_only_terms": dict(vep_only.most_common()),
        "n_hgvsp": len(with_p),
        "hgvsp_agree": p_ok,
        "hgvsp_pct": round(100 * p_ok / len(with_p), 2) if with_p else 0.0,
        "hgvsp_stored_agree": sum(
            normalise_vep_hgvsp(r["stored_hgvsp"]) == r["vep_hgvsp"] for r in with_p
        ),
        "rows_per_transcript_gt1": sum(r["n_rows"] > 1 for r in results),
        "matched_not_mane": sum(
            any(c != "1" for c in r["canonical"].split(","))
            for r in results
            if r["n_rows"]
        ),
        "vcfclick_only_coding_or_splice": len(extra),
        "term_discordant": dict(classes.most_common()),
        "hgvsp_discordant_by_vep_term": dict(p_classes.most_common()),
    }


def main() -> int:
    env = os.environ
    missing = [
        k
        for k in ("CSQ_VEP_TRUTH", "CSQ_VEP_VCF", "CSQ_VEP_GFF", "CSQ_VEP_FASTA")
        if not env.get(k)
    ]
    if missing:
        print(f"set {', '.join(missing)}", file=sys.stderr)
        return 2
    rows = ingest_and_query(
        env["CSQ_VEP_VCF"],
        env["CSQ_VEP_GFF"],
        env["CSQ_VEP_FASTA"],
        env.get("VCFCLICK_BIN", "vcfclick"),
    )
    truth = read_truth(env["CSQ_VEP_TRUTH"])
    results = compare(truth, rows)
    if env.get("CSQ_VEP_OUT"):
        with open(env["CSQ_VEP_OUT"], "w", newline="") as fh:
            w = csv.DictWriter(
                fh, fieldnames=list(results[0]), delimiter="\t", lineterminator="\n"
            )
            w.writeheader()
            w.writerows(results)
    s = summary(results, extra_rows(truth, rows))
    print(json.dumps(s, indent=2))
    min_term = float(env.get("CSQ_VEP_MIN_TERM", 98))
    min_p = float(env.get("CSQ_VEP_MIN_HGVSP", 97))
    return 0 if s["term_pct"] >= min_term and s["hgvsp_pct"] >= min_p else 1


if __name__ == "__main__":
    sys.exit(main())
