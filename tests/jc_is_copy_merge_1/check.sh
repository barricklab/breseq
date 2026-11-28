#!/bin/bash
#
# A real loss at an end of a linear sequence must stay called
# (MutationPredictor::ignore_missing_coverage_taper_at_linear_end).
#
# AP025630 (linear) has no reads over 1-1384 and 80011-81244 apart from a few bases. Both MCs touch a
# sequence end, but more than a thousand of their bases have zero depth (sequence_end_zero_coverage_length),
# which no coverage taper gives. They must not be ignore=SEQUENCE_END.
#
# Usage: check.sh <annotated.gd>. Exits non-zero naming what went wrong.

GD="$1"
fail() { echo "CHECK FAILED: $*"; exit 1; }
[ -f "${GD}" ] || fail "no .gd: ${GD}"

for spec in "1 1384" "80011 81244"; do
    set -- ${spec}
    m=`awk -F'\t' -v a="$1" -v b="$2" '$1 == "MC" && $4 == "AP025630" && $5 == a && $6 == b' "${GD}"`
    [ -n "${m}" ] || fail "no MC AP025630 $1-$2: the case is not exercised"
    z=`echo "${m}" | tr '\t' '\n' | grep "^sequence_end_zero_coverage_length=" | sed 's/.*=//'`
    [ -n "${z}" ] && [ "${z}" -gt 25 ] || fail "MC AP025630 $1-$2 should have a long zero-depth stretch (sequence_end_zero_coverage_length=${z})"
    echo "${m}" | tr '\t' '\n' | grep -qx "ignore=SEQUENCE_END" && fail "real end loss MC AP025630 $1-$2 is ignore=SEQUENCE_END"
done

echo "check.sh: real end losses kept"
exit 0
