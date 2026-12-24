#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# Failure test: an INT with 'delete=1' removes its donor, so a mutation located in that donor that
# does not say 'before' has nothing left to be applied to. APPLY must stop and say so, not place
# the mutation on whatever bases now have that coordinate.
EXPECTED_EXIT_CODE=1

TESTCMD="\
    ${GDTOOLS} \
        APPLY \
        -f FASTA \
        -o ${SELF}/output.fasta \
        -r ${DATADIR}/REL606/REL606.fragment.gbk \
        ${SELF}/input.gd \
    "

do_test $1 ${SELF}
