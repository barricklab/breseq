#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# NORMALIZE removes the bases that a SUB replaces with themselves, and leaves split insertions alone.
#
# Expected: 1 SUB => SNP, 2 SUB => INS, 3 SUB => DEL, 4 SUB => INS that then moves to the end of its
# homopolymer, 5 a smaller SUB. 8 is mediated, so it stays as written.
# 6 and 7 are two pieces of one insertion in a homopolymer. Their order only means something where
# they are, so neither moves.

CURRENT_OUTPUTS[0]="${SELF}/output.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"

TESTCMD="\
    ${GDTOOLS} NORMALIZE -o ${SELF}/output.gd -r ${DATADIR}/REL606/REL606.fragment.gbk ${SELF}/input.gd \
    "

do_test $1 ${SELF}
