#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# Reading replacements from VCF. Only the difference in length used to be kept, so AAA to TG was read
# as a 1-bp DEL.
#
# Expected:
# output.round_trip.gd  Every SUB in input.gd comes back with the same position, size and new bases,
#                including those that share bases with the reference at one end.
# output.gd      other.vcf, in order: a DEL of the first two bases, anchored by the base after it; a
#                shorter, a longer and a same-length SUB; a DEL (6003, 3 bp) and an INS (CCA after 7002)
#                that have shared bases on both sides; and a SUB in lower case. The last four lines
#                (<DEL>, '.', '*', and one that changes nothing) are skipped with a warning.

CURRENT_OUTPUTS[0]="${SELF}/output.round_trip.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected_round_trip.gd"
CURRENT_OUTPUTS[1]="${SELF}/output.gd"
EXPECTED_OUTPUTS[1]="${SELF}/expected.gd"

TESTCMD="\
    ${GDTOOLS} CONVERT -f VCF -o ${SELF}/output.vcf -r ${DATADIR}/REL606/REL606.fragment.gbk ${SELF}/input.gd \
    && ${GDTOOLS} CONVERT -f GD -o ${SELF}/output.round_trip.gd ${SELF}/output.vcf \
    && ${GDTOOLS} CONVERT -f GD -o ${SELF}/output.gd ${SELF}/other.vcf \
    "

do_test $1 ${SELF}
