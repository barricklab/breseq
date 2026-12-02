#!/bin/bash
#
# Reads that TIE between a junction and another place in the reference (JunctionTiedRegisters,
# settle_tied_mate and HeldTiedRead in resolve_alignments.cpp).
#
# tests/data/tied_origin_copy (make_tied_origin_copy_data.py) is a 20-kb CIRCULAR reference whose
# 500 bp across the origin (the last 300 bases, then the first 200) also occur, reverse-complemented,
# at 10001-10500. The sample is the reference itself, read at 2x150 from ~500-bp fragments that may
# wrap the origin. A read across the origin aligns to the origin junction and, contiguously and
# perfectly, to the inverted copy: the two tie, and a tie goes to the reference. Before ties were
# handled, the origin junction kept only the reads reaching past the copy, looked skewed and was
# rejected; its reads stayed at the copy as unique, and both ends of the sequence lost coverage.
# This was dcasm's Brassicibacter thermophilus AP042446 (HiFi), with a 484-bp inverted copy of its
# origin region.
#
# check.sh states what the result must mean.

SELF=`dirname ${BASH_SOURCE}`
TEST_CORES=2
. ${SELF}/../common.sh

CURRENT_OUTPUTS[0]="${SELF}/data/annotated.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"
REFERENCE_ARG="-r ${DATADIR}/tied_origin_copy/tied_origin_copy.gbk"
READS="${DATADIR}/tied_origin_copy/tied_origin_copy_R1.fastq.gz ${DATADIR}/tied_origin_copy/tied_origin_copy_R2.fastq.gz"

TESTCMD=" \
    ${BRESEQ} \
        ${BRESEQ_TEST_THREAD_ARG} \
        -o ${SELF} \
        ${REFERENCE_ARG} \
        ${READS} \
    && bash ${SELF}/check.sh ${SELF}/data/annotated.gd ${SELF}/data/reference.bam \
    "

do_test $1 ${SELF}
