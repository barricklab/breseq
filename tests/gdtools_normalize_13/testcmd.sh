#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# Polymorphic mutations at one place can be alternatives in different genomes, not changes to the same
# one, so NORMALIZE (and breseq -p, which uses the same code) follows stricter rules for them.
#
# Expected:
# 1, 2  Alternative insertions written at one position. Both move to the end of the homopolymer (478)
#       and neither gets insert_position=2, which would say that both are in the same genome.
# 3, 4  The DEL stops just before the SNP in the same homopolymer (5570).
# 5, 6  Written at different positions. 6 moves to the end (8500) and 5 stops before it (8499).
# 7, 8  They overlap as written, so neither moves.
# 9     No repeat follows, so it stays.
# 10,11 The SNP is inside the amplified block. It must not keep the AMP from staying an AMP.

CURRENT_OUTPUTS[0]="${SELF}/output.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"

TESTCMD="\
    ${GDTOOLS} NORMALIZE --dont-check-apply -o ${SELF}/output.gd -r ${DATADIR}/REL606/REL606.fragment.gbk ${SELF}/input.gd \
    "

do_test $1 ${SELF}
