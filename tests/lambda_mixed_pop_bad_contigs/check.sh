#!/bin/bash
#
# What lambda_mixed_pop_bad_contigs must mean for missing coverage at sequence ends
# (MutationPredictor::ignore_missing_coverage_taper_at_linear_end).
#
#   - MC NC_001416 1-2 is the coverage taper at the start of linear lambda: it must be
#     ignore=SEQUENCE_END and must not become a DEL.
#   - AF322221 and REL606-5 are contigs the sample does not contain (REL606-5 does get 5 stray
#     uniquely placed reads). Their MCs run end to end and must stay called, each with its DEL.
#   - lambda-deletion-junction is covered almost only by reads that also match lambda, so its
#     coverage fit fails, but the reads crossing the deletion junction place uniquely on it. It must
#     not be called missing (unfit_target_support, identify_mutations.cpp).
#
# Usage: check.sh <annotated.gd> <data/summary.json>. Exits non-zero naming what went wrong.

GD="$1"
SUMMARY="$2"
fail() { echo "CHECK FAILED: $*"; exit 1; }
[ -f "${GD}" ] || fail "no .gd: ${GD}"
[ -f "${SUMMARY}" ] || fail "no summary.json: ${SUMMARY}"

mc() { awk -F'\t' -v s="$1" -v a="$2" -v b="$3" '$1 == "MC" && $4 == s && $5 == a && $6 == b' "${GD}"; }
del() { awk -F'\t' -v s="$1" -v a="$2" -v b="$3" '$1 == "DEL" && $4 == s && $5 == a && $6 == b' "${GD}"; }

taper=`mc NC_001416 1 2`
[ -n "${taper}" ] || fail "no taper MC NC_001416 1-2: the case is not exercised"
echo "${taper}" | tr '\t' '\n' | grep -qx "ignore=SEQUENCE_END" || fail "taper MC NC_001416 1-2 is not ignore=SEQUENCE_END: ${taper}"
[ -z "`awk -F'\t' '$1 == "DEL" && $4 == "NC_001416" && $5 == 1' "${GD}"`" ] || fail "the taper MC became a DEL"

for spec in "AF322221 1 687" "REL606-5 1 46298"; do
    set -- ${spec}
    m=`mc $1 $2 $3`
    [ -n "${m}" ] || fail "no MC $1 $2-$3 for a contig with no reads"
    echo "${m}" | grep -q "ignore=" && fail "MC $1 $2-$3 (a contig with no reads) is ignored: ${m}"
    [ -n "`del $1 $2 $(( $3 - $2 + 1 ))`" ] || fail "no DEL $1 $2 $(( $3 - $2 + 1 )) for a contig with no reads"
done

# The repeat-only record: its fit failed (the case is live), and it is not called missing.
cutoff=`python3 -I -c '
import json, sys
print(json.load(open(sys.argv[1]))["references"]["reference"]["lambda-deletion-junction"]["coverage_deletion_coverage_propagation_cutoff"])
' "${SUMMARY}"` || fail "could not read lambda-deletion-junction's coverage fit from ${SUMMARY}"
awk -v c="${cutoff}" 'BEGIN { exit !(c < 0) }' \
    || fail "lambda-deletion-junction's coverage fit did not fail (propagation cutoff ${cutoff}): the case is not exercised"
m=`awk -F'\t' '($1 == "MC" || $1 == "DEL") && $4 == "lambda-deletion-junction"' "${GD}"`
[ -z "${m}" ] || fail "lambda-deletion-junction is called missing: ${m}"

echo "check.sh: sequence-end and repeat-only sequence MC checks passed"
exit 0
