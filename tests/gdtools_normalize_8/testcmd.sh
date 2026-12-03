#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# NORMALIZE does not call gene conversions by default, and marks what could be one.
#
# The input is gdtools_normalize_7's: SNP 10028 C (explained by no copy of the repeat) and SNP
# 10210 G (the donor copy's base). Run plainly, both SNPs must come through as SNPs. SNP 10210 is
# marked as a possible gene conversion (possible_donors names the matching base of the other copy,
# REL606-5:31745(+)); SNP 10028 matches no copy and is not marked.
#
# The second run asks for conversions with the default --con-minimum-mutations 2. One mutation
# that produces another copy's base is not evidence of a conversion, so nothing qualifies and the
# output must be the same file.

CURRENT_OUTPUTS[0]="${SELF}/output.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"

TESTCMD="\
    ${GDTOOLS} \
        NORMALIZE \
        -o ${SELF}/output.gd \
        -r ${DATADIR}/REL606/REL606.fragment.gbk \
        ${SELF}/../gdtools_normalize_7/input.gd \
    && grep -q 'possible_donors=REL606-5:31745(+)' ${SELF}/output.gd \
    && ${GDTOOLS} \
        NORMALIZE \
        --predict-gene-conversions \
        --con-minimum-mutations 2 \
        -o ${SELF}/output_called.gd \
        -r ${DATADIR}/REL606/REL606.fragment.gbk \
        ${SELF}/../gdtools_normalize_7/input.gd \
    && cmp ${SELF}/output.gd ${SELF}/output_called.gd \
    "

do_test $1 ${SELF}
