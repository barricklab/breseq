#!/bin/bash
#
# DP items made by chance clusters of a library's own insert-size tail (dp_insert_tail_null,
# dp_evidence.cpp).
#
# tests/data/dp_insert_tail (make_dp_insert_tail_data.py) is a 12-kb reference and 2x150 FR pairs
# whose fragments are about 250 bp, so the mates overlap and DP's skew test has no power -- the shape
# of a MiSeq 2x300 Tolypothrix library (SRR21198993) in which 13 such DPs were accepted. A few dozen
# fragments of 600-800 bp are placed at random on top: discordant only because they are longer than
# the cutoff. The sample matches the reference, so every DP item is a chance cluster of tail pairs,
# and the edge-weight background fit, which sees only regions already seeded with three or more
# reads, has no weight-1 or weight-2 edges to fit and leaves them at its uniform-placement floor.
#
# check.sh requires that the insert-tail null rejected at least one item the floor alone would have
# kept, and that no DP and no mutation is predicted.

SELF=`dirname ${BASH_SOURCE}`
TEST_CORES=2
. ${SELF}/../common.sh

CURRENT_OUTPUTS[0]="${SELF}/data/annotated.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"

TESTCMD=" \
    ${BRESEQ} \
        ${BRESEQ_TEST_THREAD_ARG} \
        -o ${SELF} \
        -r ${DATADIR}/dp_insert_tail/dp_insert_tail.fna \
        ${DATADIR}/dp_insert_tail/dp_insert_tail_R1.fastq.gz \
        ${DATADIR}/dp_insert_tail/dp_insert_tail_R2.fastq.gz \
    && bash ${SELF}/check.sh ${SELF}/data/annotated.gd ${SELF}/data/summary.json \
    "

do_test $1 ${SELF}
