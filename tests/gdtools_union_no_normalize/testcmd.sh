#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# no_normalize=1 is not part of what makes two mutations the same, so UNION and INTERSECT combine a
# marked and an unmarked one at the same position. The result must be marked whichever file is first.
# It used to be marked only when the marked file was.
#
# Expected: one DEL at 5568, with no_normalize=1, in all four outputs. The same DEL written at 5573
# is a different mutation.

CURRENT_OUTPUTS[0]="${SELF}/output.union_1.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected_union_1.gd"
CURRENT_OUTPUTS[1]="${SELF}/output.union_2.gd"
EXPECTED_OUTPUTS[1]="${SELF}/expected_union_2.gd"
CURRENT_OUTPUTS[2]="${SELF}/output.intersect_1.gd"
EXPECTED_OUTPUTS[2]="${SELF}/expected_intersect_1.gd"
CURRENT_OUTPUTS[3]="${SELF}/output.intersect_2.gd"
EXPECTED_OUTPUTS[3]="${SELF}/expected_intersect_2.gd"

TESTCMD="\
    ${GDTOOLS} UNION -o ${SELF}/output.union_1.gd ${SELF}/marked.gd ${SELF}/unmarked.gd \
    && ${GDTOOLS} UNION -o ${SELF}/output.union_2.gd ${SELF}/unmarked.gd ${SELF}/marked.gd \
    && ${GDTOOLS} INTERSECT -o ${SELF}/output.intersect_1.gd ${SELF}/marked.gd ${SELF}/unmarked.gd \
    && ${GDTOOLS} INTERSECT -o ${SELF}/output.intersect_2.gd ${SELF}/unmarked.gd ${SELF}/marked.gd \
    "

do_test $1 ${SELF}
