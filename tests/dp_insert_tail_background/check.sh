#!/bin/bash
#
# What dp_insert_tail_background's run must mean. See testcmd.sh.
#
# Usage: check.sh <annotated.gd> <data/summary.json>. Exits non-zero naming what went wrong.

GD="$1"
SUMMARY="$2"

fail() { echo "CHECK FAILED: $*"; exit 1; }

[ -f "${GD}" ] || fail "no .gd: ${GD}"
[ -f "${SUMMARY}" ] || fail "no summary.json: ${SUMMARY}"

# The DP summary fields the gate reports (a flat "key": value search; the names are unique).
field() { grep -o "\"$1\": *[0-9.e+-]*" "${SUMMARY}" | head -1 | sed 's/.*: *//'; }

tail_pairs=`field insert_tail_pairs`
by_tail=`field items_rejected_insert_tail`
accepted=`field items_accepted`
[ -n "${tail_pairs}" ] && [ "${tail_pairs}" -gt 0 ] || fail "no insert-tail pairs collected (insert_tail_pairs=${tail_pairs})"
[ -n "${by_tail}" ] && [ "${by_tail}" -ge 1 ] \
    || fail "the insert-tail null rejected nothing the floor would have kept (items_rejected_insert_tail=${by_tail}): the case is not exercised"
[ "${accepted}" = "0" ] || fail "${accepted} DP item(s) accepted; every DP here is a chance cluster of tail pairs"

# Each item it rejected says so: DISCORDANT_PAIR_SUPPORT, with an expected chance count above the cutoff.
n=`awk -F'\t' '$1 == "DP" && /reject=([^\t]*,)?DISCORDANT_PAIR_SUPPORT/ {
        for (i = 1; i <= NF; i++) if ($i ~ /^background_e_value=/) { split($i, kv, "="); if (kv[2] + 0 > 0.05) c++ }
    } END { print c + 0 }' "${GD}"`
[ "${n}" -ge 1 ] || fail "no DP rejected DISCORDANT_PAIR_SUPPORT with background_e_value above the 0.05 cutoff"

m=`awk -F'\t' '$1 ~ /^(SNP|SUB|DEL|INS|MOB|AMP|INV|CON|INT)$/' "${GD}"`
[ -z "${m}" ] || fail "a mutation is predicted: ${m}"

echo "check.sh: insert-tail checks passed (${tail_pairs} tail pairs, ${by_tail} item(s) rejected by the tail null)"
exit 0
