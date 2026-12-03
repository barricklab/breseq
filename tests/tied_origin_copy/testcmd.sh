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
# The same run carries a second case on a second circular sequence (mixed-origin-base, 1.5 kb at
# about 1200x): half the sample has another base at position 1. Both alleles cross the origin, so
# they are two junctions, and the variant one must get a frequency against the exact origin junction
# (assign_origin_junction_frequencies) and stay a polymorphism, not become a consensus SUB of base 1.
# The depth is deliberate: at ordinary depth each allele has half the read starts the evenness test
# expects, and both junctions are rejected as skewed before a frequency matters.
#
# And a third case on a third circular sequence (repeat-element-copy): three copies of a composite
# element, IS copy / middle segment / IS copy, where the sample has the other copies' bases at four
# positions of the reference's first copy. No read is placed uniquely anywhere in that copy, so the
# few bases with no reads grow into a missing-coverage item from its first IS copy to its second,
# and that used to be called a deletion between them (predictMCplusJCtoDEL case (2)). It must not
# be, because under a tenth of the item has no reads at all; left unassigned, the item is marked
# with the other two copies as possible gene conversion donors (possible_donors). With the rule
# switched off this test fails on DEL 1901 1700.
#
# check.sh states what the result must mean for each case.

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
