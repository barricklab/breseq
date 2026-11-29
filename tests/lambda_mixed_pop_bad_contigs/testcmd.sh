#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
TEST_CORES=4
. ${SELF}/../common.sh

CURRENT_OUTPUTS[0]="${SELF}/data/annotated.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"
# lambda_deletion_junction.fna is the 40 bp either side of the sample's 5,996-bp lambda deletion
# (21738-27733), joined: every base of it is also in lambda, but the reads crossing the deletion
# junction place uniquely on it -- a reference sequence covered almost only by repeat reads that is
# nonetheless present (see check.sh). 40 bp keeps a repeat read over each of its positions with these
# 35-bp reads, and stays clear of the SNP at 21714. Its cost: the junction reads align to it, so this
# run no longer calls the lambda DEL 21738 or its JC (the MC remains; lambda_mixed_pop calls the DEL).
REFERENCE_ARG="-r ${DATADIR}/lambda/lambda.gbk -r ${DATADIR}/lambda/other.gbk -r ${DATADIR}/REL606/REL606.fragment.gbk -r ${DATADIR}/lambda/lambda_deletion_junction.fna"

TESTCMD="\
    ${BRESEQ} \
    ${BRESEQ_TEST_THREAD_ARG} \
    --output-unmapped-reads \
    -o ${SELF} \
    ${REFERENCE_ARG} \
    ${DATADIR}/lambda/lambda_mixed_population.fastq.gz ; \
    if [ ! -f "${SELF}/data/unmapped_reads.fastq.gz" ]; then \
        echo 'Unmapped read fastq file not created!'; \
        exit 1; \
    fi \
    && bash ${SELF}/check.sh ${SELF}/data/annotated.gd ${SELF}/data/summary.json \
    "

do_test $1 ${SELF}
