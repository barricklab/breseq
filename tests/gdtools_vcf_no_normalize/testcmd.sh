#!/bin/bash

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

# A VCF file has nowhere but INFO to say that an indel is kept away from its standard position, so
# no_normalize=1 is written there as NO_NORMALIZE=<Genome Diff position>. MutInt uses the same key.
#
# Expected:
# output.round_trip.gd  The same mutations and marks as input.gd, including a deletion of the first bases of
#                a sequence, which is anchored by the base after it.
# output.gd      other.vcf has indels at their leftmost positions. The first two go to the positions
#                they name (5570 and 8496), marked. The third has the key as a flag, so it is marked
#                where it is. 990 is not a position the fourth can be at, so it is not marked.
# output.no_ref.gd  Without -r only the flag can be honored.

# The date and the breseq version are in the VCF header
DIFF_IGNORE='^##(fileDate|source)='

CURRENT_OUTPUTS[0]="${SELF}/output.vcf"
EXPECTED_OUTPUTS[0]="${SELF}/expected.vcf"
CURRENT_OUTPUTS[1]="${SELF}/output.round_trip.gd"
EXPECTED_OUTPUTS[1]="${SELF}/expected_round_trip.gd"
CURRENT_OUTPUTS[2]="${SELF}/output.gd"
EXPECTED_OUTPUTS[2]="${SELF}/expected.gd"
CURRENT_OUTPUTS[3]="${SELF}/output.no_ref.gd"
EXPECTED_OUTPUTS[3]="${SELF}/expected_no_ref.gd"

TESTCMD="\
    ${GDTOOLS} CONVERT -f VCF -o ${SELF}/output.vcf -r ${DATADIR}/REL606/REL606.fragment.gbk ${SELF}/input.gd \
    && ${GDTOOLS} CONVERT -f GD -o ${SELF}/output.round_trip.gd -r ${DATADIR}/REL606/REL606.fragment.gbk ${SELF}/output.vcf \
    && ${GDTOOLS} CONVERT -f GD -o ${SELF}/output.gd -r ${DATADIR}/REL606/REL606.fragment.gbk ${SELF}/other.vcf \
    && ${GDTOOLS} CONVERT -f GD -o ${SELF}/output.no_ref.gd ${SELF}/other.vcf \
    "

do_test $1 ${SELF}
