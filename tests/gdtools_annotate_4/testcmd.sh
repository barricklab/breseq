#!/bin/bash

# Issue #428: two SNPs in one codon of dnaX, whose ribosomal-slippage CDS
# join(92..1375,1375..1386) repeats base 1375. That base therefore gets one more
# gene entry (tau, gamma, gamma) than its neighbor 1374 (tau, gamma), and the
# same-codon merge in annotate_mutations used to index past the end of the shorter
# transl_table list: a segfault on Linux, "translation table #0" on macOS.
#
# Base 1375 is read twice by gamma: as codon 428 position 3 in its first piece and
# as codon 429 position 1 in its second. 1374 C->A alone is A428E (GCA->GAA) and
# 1375 A->T alone is A428A (GCA->GCT); together codon 428 is GAT, so tau and gamma's
# first piece read A428D, and gamma's second piece reads K429* (AAA->TAA).
#
# The second annotation reads the same reference after a round trip through GFF3,
# as a breseq run does (data/reference.gff3). tau and gamma share locus_tag b0470,
# and when they were written with the same ID they were read back as ONE feature
# with three pieces, which put gamma's codons at 1072 and 1073 of "tau". The two
# outputs must be identical.

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

CURRENT_OUTPUTS[0]="${SELF}/output.gd"
EXPECTED_OUTPUTS[0]="${SELF}/expected.gd"
CURRENT_OUTPUTS[1]="${SELF}/output_gff3.gd"
EXPECTED_OUTPUTS[1]="${SELF}/expected_gff3.gd"

TESTCMD="\
    ${GDTOOLS} \
        ANNOTATE \
        -f GD \
        -o ${SELF}/output.gd \
        -r ${DATADIR}/dnaX/dnaX_region.gbk \
        ${SELF}/input.gd \
    && mkdir -p ${SELF}/data \
    && ${BRESEQ} \
        CONVERT-REFERENCE \
        -f GFF3 \
        -o ${SELF}/data/dnaX_region.gff3 \
        ${DATADIR}/dnaX/dnaX_region.gbk \
    && ${GDTOOLS} \
        ANNOTATE \
        -f GD \
        -o ${SELF}/output_gff3.gd \
        -r ${SELF}/data/dnaX_region.gff3 \
        ${SELF}/input.gd \
    "

do_test $1 ${SELF}
