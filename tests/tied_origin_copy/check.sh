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

# No mutation is called (gene conversions are not called by default, and the third sequence's is
# only marked, below), and no discordant-pair item that is neither ignored nor rejected.
muts=`awk -F'\t' '$1 ~ /^(SNP|SUB|DEL|INS|MOB|AMP|INV|CON|INT)$/' "${GD}"`
[ -z "${muts}" ] || fail "mutations predicted: ${muts}"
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

# Second sequence: half the sample has another base at position 1 of a circular sequence. The variant
# is a junction from base 2 to the last base that carries the base as unique read sequence. It must
# be accepted, have a frequency near one half measured against the exact origin junction (it has no
# reads at its sides, and used to come out NA / "unknown"), and be a polymorphism -- so that the
# "no mutation" check above also means no consensus SUB of base 1.
MIXED="mixed-origin-base"
MIXED_LENGTH=1500
mjc=`awk -F'\t' -v s="${MIXED}" -v L="${MIXED_LENGTH}" '$1 == "JC" && $4 == s && $5 == 2 && $6 == 1 && $7 == s && $8 == L && $9 == -1 && /unique_read_sequence=/' "${GD}"`
[ -n "${mjc}" ] || fail "no JC ${MIXED} 2 (+1) / ${MIXED_LENGTH} (-1) with unique read sequence: the mixed base is not exercised"
echo "${mjc}" | grep -q "reject=" && fail "the mixed-base origin JC is rejected: `field "${mjc}" reject`"
mfreq=`field "${mjc}" frequency`
[ "${mfreq}" != "NA" ] || fail "the mixed-base origin JC has no frequency"
awk -v f="${mfreq}" 'BEGIN { exit !(f >= 0.35 && f <= 0.65) }' || fail "the mixed-base origin JC has frequency ${mfreq}, expected about 0.5"
[ "`field "${mjc}" prediction`" = "polymorphism" ] || fail "the mixed-base origin JC is `field "${mjc}" prediction`, not polymorphism"

# Third sequence: three copies of a composite element (IS, middle segment, IS); the sample has the
# other copies' bases at four positions of the first copy's middle segment (2393-2408) and nothing
# is deleted. The case is live when a missing-coverage item runs from that copy's first IS copy
# (1201-1900) to its second (2901-3600), which is what used to be called a deletion between them.
# The "no mutation" check above already fails on that DEL; this says so by name. Left unassigned,
# the item must reach the gene conversion step, which reads the other copies' bases at doubled
# depth there and marks it with possible_donors: one stretch in each of the other two copies
# (5101-7500 and 8901-11300), on the same strand.
ELEMENT="repeat-element-copy"
emc=`awk -F'\t' -v s="${ELEMENT}" '$1 == "MC" && $4 == s && $5 >= 1201 && $5 <= 1900 && $6 >= 2901 && $6 <= 3600' "${GD}"`
[ -n "${emc}" ] || fail "no MC from the first IS copy of ${ELEMENT} to the second: the element case is not exercised"
edel=`awk -F'\t' -v s="${ELEMENT}" '$1 == "DEL" && $4 == s' "${GD}"`
[ -z "${edel}" ] || fail "a deletion called on ${ELEMENT} from an MC with almost no bases without reads: ${edel}"
grep -q "zero_coverage_length=" "${GD}" && fail "the internal zero_coverage_length count is in the output"
edonors=`field "${emc}" possible_donors`
[ -n "${edonors}" ] || fail "the MC on ${ELEMENT} is not marked with possible_donors"
echo "${edonors}" | awk -F, -v s="${ELEMENT}" '{
    if (NF != 2) exit 1
    for (i = 1; i <= NF; i++) {
      if ($i !~ ("^" s ":[0-9]+-[0-9]+\\(\\+\\)$")) exit 1
      split($i, a, /[:\-(]/); n = length(a)
    }
    split($1, b, ":"); split(b[2], c, /[-(]/); if (!(c[1] >= 5101 && c[2] <= 7500)) exit 1
    split($2, b, ":"); split(b[2], c, /[-(]/); if (!(c[1] >= 8901 && c[2] <= 11300)) exit 1
  }' || fail "possible_donors on the MC of ${ELEMENT} is not one forward stretch in each of the other two copies: ${edonors}"

echo "check.sh: tied origin copy checks passed (tied registers ${tied}, resolved ${resolved}, ambiguous ${ambiguous}; mixed origin base at ${mfreq}; element copy marked with possible donors, not deleted)"
exit 0
