#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# no_normalize=1 keeps a mutation exactly as it is written, through every step of NORMALIZE.
#
# 1-4 are marked: a DEL and an INS inside homopolymers, a SUB that only removes a base, and an INS
# with a repeat_length long enough that it would be rewritten as an AMP somewhere else if it were
# not marked.
#
# Expected: 1-4 are unchanged. 5-7 are the same kinds of mutation without the mark: 5 and 6 move to
# the end of their homopolymers and 7 becomes a DEL there.

CURRENT_OUTPUTS[0]="${SELF}/output.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"

TESTCMD="\
    ${GDTOOLS} NORMALIZE -o ${SELF}/output.gd -r ${DATADIR}/REL606/REL606.fragment.gbk ${SELF}/input.gd \
    "

do_test $1 ${SELF}
