#!/bin/bash
#
# What gdtools_apply_int_con_donor's output must mean. See testcmd.sh.
#
# Usage: check.sh <output.fasta>. Exits non-zero naming what went wrong.
#
# Every expected string below was written out from the two reference sequences by hand-following
# the rule each case states, not taken from gdtools output, so a golden rebuild cannot quietly
# accept a wrong donor.

FASTA="$1"

fail() { echo "CHECK FAILED: $*"; exit 1; }

[ -f "${FASTA}" ] || fail "no output FASTA: ${FASTA}"

# The plasmid was integrated whole with delete=1, so only the chromosome fragment is left.
[ `grep -c "^>" "${FASTA}"` -eq 1 ] || fail "expected 1 sequence, the plasmid should have been removed"

SEQ=`grep -v '^>' "${FASTA}" | tr -d '\n' | tr 'acgt' 'ACGT'`

[ ${#SEQ} -eq 57826 ] || fail "expected 57826 bases, found ${#SEQ}"

# has <count> <what> <bases>: the bases occur exactly <count> times
has() {
    local n=`echo "${SEQ}" | grep -o -F "$3" | wc -l | tr -d ' '`
    [ "${n}" -eq "$1" ] || fail "$2 (found ${n}, expected $1)"
}

# INT 3: donor 2001-2200 is found after the INS at 1000 moved it, and it carries SNP 1, which is
# at an earlier position and so was applied first.
has 1 "INT 3" \
    AAGGCAATGCCGAAACAGCACCACTGGAGTTGCGGCATCGATCCGTAACAGTCCACGCGGTGTATTACGCGTCTCCATAATTTCTGATTCTGCCGCTGCCATCTCCTGCAAAATAGACTGTACGCGACGAAAATAACGCTCGCCTTCTTCCGTCAGGCTAAGTTGTCGCGTGGTCCGATTAAGCAGGCTAACGCCAAGTTTCATCTCCAGCTTTTGCAGAAGGGCGCTAC

# CON 4 and 5: a one-base donor, forward (G) and with strand=-1 (its complement, C)
has 1 "CON 4 and 5" \
    TGAAAAATATCTGGGAACCACGTTCTTGGGAGCACACCAT

# CON 6: strand=-1 with ascending coordinates is the reverse complement of 26001-26030
has 1 "CON 6" \
    GTTATGCAACTGCGAACAAATAACATATCGATATAACGTTCAACTATAGCTGCGCACAA

# INT 7: strand=1 with start > end crosses the plasmid origin (10400-10411 then 1-20)
has 1 "INT 7" \
    CGCCGGGTTTGCGCCAAGGGCGATCGGTGCGGGCCTCTTCGCTATTATGCGCCTGGTTAATC

# INT 8: the same origin-crossing donor with strand=-1 is its reverse complement
has 1 "INT 8" \
    CATGTGGATATGGACTAATAGCGAAGAGGCCCGCACCGATCGCCCTTTGCTTTTTCGCAGCG

# INT 10: the donor is after the target, so SNP 9 in it is applied later and is not in the copy.
# SNP 11 says before=10 and is.
has 1 "INT 10" \
    CAGGTCCAGCTCTTCTAAAAATCAGCCAGTGTGAAACTGCGAGTCTTTCCCTCCGCGCATGACCCGCCAG

# INT 10: the donor itself ends up with both SNPs
has 1 "INT 10" \
    TTCCCCGGTGGGTGATAAAAATCACCCAGTGTGAAACTGCGAGTCTTTCCCTCCGGCGTGATGGTTTCCA

# INT 12 delete=1: the donor is at the target, carrying SNP 14 (before=12)
has 1 "INT 12 delete=1" \
    AAACCGCGCCTATGACATTATCTTTTCGATAGTGTTTGCTGTCGGTTATTGTGTGGTCGCTGAACTATTTCCAAAAATTAAACTCTGGCAGGGCTTACTGGCAGGTGCTTTAGCCAGAGGCCGCCCAGCG

# INT 12 delete=1: the donor is gone from where it was
has 1 "INT 12 delete=1" \
    GGTTGGTGTTACGCACAACTTTTTGTTCAT

# SNP 13: a mutation after the removed donor is still placed on the right base
has 1 "SNP 13" \
    GCCGTTACCGATTTAACGTACTAATTCGTG

# INT 15 mediated=IS1: a new IS1 copy sits between the upstream flank and the donor
has 1 "INT 15 mediated=IS1" \
    ACGCCCTGAAATCCTGGTGATGCTGCCAACTTACTGATTTAGTGTATGATGGTGTTTTTGAGGTGCTCCAGTGGCTTCTGTTTCTATCAGCTGTCCCTCCTGTTCAGCTACTGACGGGGTGGTGCGTAACGGCAAAAGCACCGCCGGACATCAGCGCTATCTCTGCTCTCACTGCCGTAAAACATGGCAACTGCAGTTCACTTACACCGCTTCTCAACCCGGTACGCACCAGAAAATCATTGATATGGCCATGAATGGCGTTGGATGCCGGGCAACTGCCCGCATTATGGGCGTTGGCCTCAACACGATTTTACGTCACTTAAAAAACTCAGGCCGCAGTCGGTAACCTCGCGCATACAGCCGGGCAGTGACGTCATCGTCTGCGCGGAAATGGACGAACAGTGGGGCTATGTCGGGGCTAAATCGCGCCAGCGCTGGCTGTTTTACGCGTATGACAGTCTCCGGAAGACGGTTGTTGCGCACGTATTCGGTGAACGCACTATGGCGACGCTGGGGCGTCTTATGAGCCTGCTGTCACCCTTTGACGTGGTGATATGGATGACGGATGGCTGGCCGCTGTATGAATCCCGCCTGAAGGGAAAGCTGCACGTAATCAGCAAGCGATATACGCAGCGAATTGAGCGGCATAACCTGAATCTGAGGCAGCACCTGGCACGGCTGGGACGGAAGTCGCTGTCGTTCTCAAAATCGGTGGAGCTGCATGACAAAGTCATCGGGCATTATCTGAACATAAAACACTATCAATAAGTTGGAGTCATTACCAACGACGGCCAGTGAATTCAAGCTTAATACGACTCACTATGCGGCTTACCGGCGG

# INT 16 delete=1 of a whole plasmid: it starts right after the target...
has 1 "INT 16 delete=1 of a whole plasmid" \
    CTGCTGCCGACGGGCTGCGGGCCTCTTCGCTATTACGCCAGCTGGCGAAAGGGGGATGTGCTGCAAGGCGATTAA

# INT 16 delete=1 of a whole plasmid: ...and ends right before the downstream flank
has 1 "INT 16 delete=1 of a whole plasmid" \
    AAATACCGCATCAGGCGCATTCGCCATTCAGGCTGCGCAACTGTTGGGAAGGGCGATCGGATTTGTTGCAGATAC

# INT 12 delete=1: the donor does not also remain at its original location
has 0 "INT 12 delete=1: the donor does not also remain at its original location" \
    GGTTGGTGTTACGCACATTATCTTTTCGATAGTGTTTGCTGTCGG

# INT 10: SNP 9 was not copied
has 0 "INT 10: SNP 9 was not copied" \
    CAGGTCCAGCTCTTCTAAAAATCACCCAGTGTGAAACTGCGAGTCTTTCCCTCCG

exit 0
