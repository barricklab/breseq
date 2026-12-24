#!/bin/bash
#
# The donor of a CON or INT: the 'strand' key, the genome it is read from, and (INT only) the
# 'mediated' and 'delete' keys.
#
#   INS 2, SNP 1, INT 3   The donor is named in original coordinates but read from the genome as
#                         mutated so far: an insertion upstream moves it, and a mutation already
#                         applied inside it (its position comes first) is copied with it.
#   CON 4, CON 5          A one-base donor is allowed. 'strand=-1' gives its complement.
#   CON 6                 'strand=-1' with ascending coordinates = the reverse complement, the same
#                         donor that the older descending form 26030-26001 names.
#   INT 7, INT 8          With 'strand' given, a start after the end means the region crosses the
#                         origin of a circular sequence, on either strand.
#   SNP 9, INT 10, SNP 11 Mutations are applied in position order, so a mutation in a donor that
#                         lies after the target is NOT in the copy -- unless it says 'before'.
#   INT 12, SNP 14, SNP 13  'delete=1' removes the donor after copying it. A mutation in it must be
#                         'before' the INT; one beyond it is still placed correctly.
#   INT 15                'mediated' adds a new mobile element copy upstream of the donor.
#   INT 16                'delete=1' of a whole plasmid leaves no plasmid sequence behind.
#
# check.sh states those outcomes from the FASTA, so a golden rebuild cannot quietly accept a
# different donor.

SELF=`dirname ${BASH_SOURCE}`
. ${SELF}/../common.sh

CURRENT_OUTPUTS[0]="${SELF}/output.fasta"
EXPECTED_OUTPUTS[0]="${SELF}/expected.fasta"

TESTCMD="\
    ${GDTOOLS} \
        APPLY \
        -f FASTA \
        -o ${SELF}/output.fasta \
        -r ${DATADIR}/REL606/REL606.fragment.gbk \
        -r ${DATADIR}/tmv_plasmid/tmv-plasmid.gbk \
        ${SELF}/input.gd \
    && bash ${SELF}/check.sh ${SELF}/output.fasta \
    "

do_test $1 ${SELF}
