#!/bin/bash
#
# Pair distance (PD) evidence next to a repeat (pd_censoring, pd_evidence.cpp).
#
# tests/data/pd_repeat_censoring (make_pd_repeat_censoring_data.py) is a 20-kb reference with two
# identical 1.2-kb copies, A at 5001-6200 and B at 13001-14200, read at 2x150 from ~500-bp fragments.
# The sample has a real 250-bp deletion starting 200 bp past copy B (14401-14650) and is otherwise the
# reference. A read wholly inside either copy matches both, so a pair with a mate there is not one PD
# can read -- and next to a copy those are the long fragments. Against the genome-wide null the pairs
# left over look short, which PD reads as an insertion: on Paraburkholderia IMGN_8 that was an accepted
# -226 bp PD next to an IS481 copy.
#
# The same reads are run twice:
#   output_baseline/  --pair-distance-no-censoring-correction: a PD at copy A's edge, z <= -3.5
#   data/             the correction (default): no PD at copy A's edge; the deletion's PD accepted
# check.sh states what each must mean. The golden is the corrected run's.

SELF=`dirname ${BASH_SOURCE}`
TEST_CORES=2
. ${SELF}/../common.sh

CURRENT_OUTPUTS[0]="${SELF}/data/annotated.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"
REFERENCE_ARG="-r ${DATADIR}/pd_repeat_censoring/pd_repeat_censoring.fna"
READS="${DATADIR}/pd_repeat_censoring/pd_repeat_censoring_R1.fastq.gz ${DATADIR}/pd_repeat_censoring/pd_repeat_censoring_R2.fastq.gz"

TESTCMD=" \
    ${BRESEQ} \
        ${BRESEQ_TEST_THREAD_ARG} \
        -o ${SELF}/output_baseline \
        ${REFERENCE_ARG} \
        --pair-distance-no-censoring-correction \
        ${READS} \
    && ${BRESEQ} \
        ${BRESEQ_TEST_THREAD_ARG} \
        -o ${SELF} \
        ${REFERENCE_ARG} \
        ${READS} \
    && bash ${SELF}/check.sh ${SELF}/output_baseline/output/output.gd ${SELF}/data/annotated.gd \
    "

do_test $1 ${SELF}
