#!/bin/bash
#
# What tied_origin_copy's result must mean. See testcmd.sh.
#
# Usage: check.sh <annotated.gd> <reference.bam>. Exits non-zero naming what went wrong.

GD="$1"
BAM="$2"
SEQ="tied-origin-copy"
LENGTH=20000

fail() { echo "CHECK FAILED: $*"; exit 1; }
field() { echo "$1" | tr '\t' '\n' | grep "^$2=" | sed 's/^[^=]*=//'; }

[ -f "${GD}" ] || fail "no annotated .gd: ${GD}"

# The origin junction is predicted, accepted, and ignored as the circular origin.
jc=`awk -F'\t' -v s="${SEQ}" -v L="${LENGTH}" '$1 == "JC" && $4 == s && $5 == 1 && $6 == 1 && $7 == s && $8 == L && $9 == -1' "${GD}"`
[ -n "${jc}" ] || fail "no origin JC ${SEQ} 1 (+1) / ${LENGTH} (-1)"
echo "${jc}" | grep -q "reject=" && fail "the origin JC is rejected: `field "${jc}" reject`"
[ "`field "${jc}" ignore`" = "CIRCULAR_CHROMOSOME" ] || fail "the origin JC is not ignored as CIRCULAR_CHROMOSOME"

# The case is live: the origin junction has registers where every read ties with the inverted copy,
# and its tied reads were seen. Mates settle most of them to the junction; the rest stay ambiguous.
tied=`field "${jc}" junction_tied_registers`
resolved=`field "${jc}" junction_tied_reads_resolved`
ambiguous=`field "${jc}" junction_tied_reads_ambiguous`
[ -n "${tied}" ] && [ "${tied}" -gt 0 ] || fail "the origin JC has no tied registers: the case is not exercised"
[ -n "${resolved}" ] && [ "${resolved}" -gt 0 ] || fail "no tied read was settled to the origin junction by its mate"
[ "${resolved}" -gt "${ambiguous:-0}" ] || fail "mates settled only ${resolved} tied reads against ${ambiguous} ambiguous"

# Both ends are covered: no MC at either end of the sequence.
mc=`awk -F'\t' -v s="${SEQ}" -v L="${LENGTH}" '$1 == "MC" && $4 == s && ($5 == 1 || $6 == L)' "${GD}"`
[ -z "${mc}" ] || fail "MC at an end of the circular sequence: ${mc}"

# The sample is the reference: no mutation, and no discordant-pair item that is neither ignored nor
# rejected.
muts=`awk -F'\t' '$1 ~ /^(SNP|SUB|DEL|INS|MOB|AMP|INV|CON|INT)$/' "${GD}"`
[ -z "${muts}" ] || fail "mutations predicted on an unmutated sample: ${muts}"
dp=`awk -F'\t' '$1 == "DP" && !/ignore=/ && !/reject=/' "${GD}"`
[ -z "${dp}" ] || fail "an accepted DP on an unmutated sample: ${dp}"

# Reads that tied the origin junction and stayed ambiguous count it as another placement: none of the
# reads at the inverted copy may claim a single placement while tying the accepted origin junction.
# (Reads wholly inside the copy's two halves already have two reference placements, so X1=2 is
# expected there either way; X1 above 2 would mean a placement was counted twice.)
if [ -f "${BAM}" ] && command -v samtools > /dev/null 2>&1; then
    over=`samtools view "${BAM}" ${SEQ}:10001-10500 | grep -c "X1:i:[3-9]"`
    [ "${over}" -eq 0 ] || fail "${over} reads at the copy have X1 above 2"
fi

echo "check.sh: tied origin copy checks passed (tied registers ${tied}, resolved ${resolved}, ambiguous ${ambiguous})"
exit 0
