#!/bin/bash
#
# What pd_repeat_censoring's two runs must mean. See testcmd.sh.
#
# Usage: check.sh <baseline output.gd> <corrected annotated.gd>. Exits non-zero naming what went wrong.

BASELINE="$1"
CORRECTED="$2"

fail() { echo "CHECK FAILED: $*"; exit 1; }

[ -f "${BASELINE}" ] || fail "no baseline .gd: ${BASELINE}"
[ -f "${CORRECTED}" ] || fail "no corrected .gd: ${CORRECTED}"

# PD items within one fragment length (600 bp) of either edge of copy A (5001-6200), which is intact.
at_copy_a() {
    awk -F'\t' '$1 == "PD" { p = $5; if ((p >= 4401 && p <= 5001) || (p >= 6200 && p <= 6800)) print }' "$1"
}
field() { echo "$1" | tr '\t' '\n' | grep "^$2=" | sed 's/^[^=]*=//'; }

# The case is live: uncorrected, the pairs left next to copy A read as a shift (an insertion).
b=`at_copy_a "${BASELINE}" | head -1`
[ -n "${b}" ] || fail "baseline (correction off) has no PD at copy A's edge: the case is not exercised"
z=`field "${b}" seed_z_score`
awk -v z="${z}" 'BEGIN { exit !(z <= -3.5) }' || fail "baseline PD at copy A has seed_z_score ${z}, expected <= -3.5"

# Corrected, nothing is left there.
c=`at_copy_a "${CORRECTED}"`
[ -z "${c}" ] || fail "corrected run still has a PD at copy A's edge: ${c}"

# The real deletion next to copy B is still found: its PD accepted, scored against the corrected null.
d=`awk -F'\t' '$1 == "PD" && $5 >= 14300 && $5 <= 14500 && !/reject=/' "${CORRECTED}"`
[ -n "${d}" ] || fail "corrected run has no accepted PD for the deletion at 14401"
[ -n "`field "${d}" censoring_corrected_z_score`" ] || fail "the deletion's PD was not scored against the corrected null: ${d}"
[ -n "`awk -F'\t' '$1 == "DEL" && $5 == 14401 && $6 == 250' "${CORRECTED}"`" ] || fail "no DEL 14401 250 in the corrected run"

echo "check.sh: PD repeat censoring checks passed"
exit 0
