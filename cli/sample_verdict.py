"""The per-sample evidence vocabulary `db segregate` and `db compare` share.

A sample's STATE at a site says what the stored data proves about it (the
SQL is cli/sample_states.py):

  0 hom_ref           stored gt=0 row that passes the gates
  1 het, 2 hom_alt    stored row that passes the gates
  3 absent_called     no row anywhere and the site's call accounting is
                      complete: called, no ALT allele, but no GQ/DP evidence
  4 no_call           a missing_genotypes row
  5 low_quality       a stored row that fails GQ/DP or allele balance
  6 absent_unknown    no row anywhere and the accounting is not complete
  7 ref_partial_site  stored gt=0 at a site where some sample has a partial
                      call ('0/.', './1'): the 0 cannot be trusted
  8 ref_alt_reads     stored gt=0 whose alt reads say otherwise

The status words grade how well the non-observations behind a candidate are
backed: `consistent` (stored, gated proof), `consistent_inferred` (a
reference read from absence under complete call accounting), `compatible`
(a sample the data cannot resolve). `reduced_penetrance` is db segregate's
own (an unaffected child that carries). Pure: no SQL, no storage.
"""

from __future__ import annotations

HOM_REF, HET, HOM_ALT, ABSENT_CALLED, NO_CALL = 0, 1, 2, 3, 4
LOW_QUALITY, ABSENT_UNKNOWN, REF_PARTIAL, REF_ALT_READS = 5, 6, 7, 8

STATE_NAMES: tuple[str, ...] = (
    "hom_ref",
    "het",
    "hom_alt",
    "absent_called",
    "no_call",
    "low_quality",
    "absent_unknown",
    "ref_partial_site",
    "ref_alt_reads",
)
N_STATES = len(STATE_NAMES)

CONSISTENT = "consistent"
CONSISTENT_INFERRED = "consistent_inferred"
COMPATIBLE = "compatible"
REDUCED_PENETRANCE = "reduced_penetrance"

CARRIES = frozenset({HET, HOM_ALT})
# the states a stored genotypes row gives (the others have no row)
STORED = frozenset({HOM_REF, HET, HOM_ALT, LOW_QUALITY, REF_PARTIAL, REF_ALT_READS})


def state_name(state: int) -> str:
    return STATE_NAMES[state]
