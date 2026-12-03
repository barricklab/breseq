#!/usr/bin/env python3
"""Generate the reference and read pairs for tests/tied_origin_copy.

Deterministic (seeded); rerun to regenerate the committed files:
    python3 tests/data/tied_origin_copy/make_tied_origin_copy_data.py tests/data/tied_origin_copy

Reference (tied_origin_copy.gbk, 20 kb, CIRCULAR): random sequence in which the ORIGIN_SPAN bases
across the origin -- the last END_PART bases followed by the first START_PART -- also occur, reverse
complemented, at COPY_START. The sample is the reference itself: nothing is mutated.

Reads: 2x150 FR pairs from fragments of about FRAGMENT_MEAN (sd FRAGMENT_SD), sampled around the
circle (a fragment may wrap the origin) at about COVERAGE x, with base qualities q30-q40 and ERROR_RATE
of bases replaced by a wrong base at q15.

Why this tests junction ties (JunctionTiedRegisters, settle_tied_mate, HeldTiedRead): a read across the
origin can only align to the reference in two pieces, or contiguously, and perfectly, to the inverted
copy. Its origin-junction alignment and its copy alignment TIE, and a tie goes to the reference -- so
before these changes the origin junction kept only the reads reaching past the copy, looked skewed,
and was rejected, leaving the reads at the copy and missing coverage at both ends. Now the mate of a
tied read settles it to the junction when it lies on one side of the origin, the reads nothing settles
count the accepted origin junction as another placement, and the junction is judged only on the
registers a read could reach.

Second sequence (same file, MIXED_NAME, MIXED_LENGTH bp, CIRCULAR): random sequence, no repeat. Its
reads (named m<N>, appended after the first sequence's, from a generator of their own so the first
sequence's reads are byte-for-byte what they were) come from a half-and-half mixture of the
reference and a variant whose base 1 is changed. A read with either base at position 1 crosses the
origin, so the two alleles are two junctions: the exact origin junction and one from base 2 that
carries the variant base as unique read sequence. The second has no reads at its sides to be
compared with, and before origin junctions were given a frequency against the exact origin junction
(assign_origin_junction_frequencies, resolve_alignments.cpp) it had none, and became a consensus SUB
of base 1 -- which, applied to the reference, came back as the opposite SUB.

Third sequence (ELEMENT_NAME, CIRCULAR, reads named e<N>, again from its own generator): a composite
element -- an IS copy, a middle segment, a second IS copy, the IS copies annotated as repeat_region
"ISX" -- present three times, as copies A, B and C, in unique sequence. In the reference, copy A's
middle segment differs from the other two at every ELEMENT_STEP-th base of ELEMENT_BLOCK bases at
its centre (four bases). The sample has the other copies' bases in all three, so no read carries
copy A's: the sample had a gene conversion there, or the reference is wrong. Nothing is deleted.
Copy A then has no uniquely placed read from one end to the other, and the few bases with no reads
at all seed a missing-coverage item that grows across the whole copy, ending in its two IS copies.
That used to be called a deletion between the IS copies (predictMCplusJCtoDEL case (2)); it must not
be when under a tenth of the item has no reads. The item is then left for the gene conversion step,
which reads the four bases at doubled depth at the other copies and marks the item with both as
possible donors (possible_donors; a CON only with --predict-gene-conversions).
The differing bases are scattered on purpose: ELEMENT_BLOCK consecutive differing bases put a 50-bp
window under the 80% identity the gene conversion step asks of a donor (gc_block_extent), so it
finds no homology across them and marks nothing.
Three copies, not two, on purpose: with two, every read over those bases is placed uniquely at copy
B, its depth there doubles, and copy number can call an amplification between copy B's IS copies
from that one tile (seen with 15 consecutive bases, not with these four). That false call is not
addressed; with three copies those reads tie between B and C.
"""
import gzip
import os
import random
import sys

SEED = 20261201
LENGTH = 20000
END_PART, START_PART = 300, 200
ORIGIN_SPAN = END_PART + START_PART
COPY_START = 10001
READ = 150
FRAGMENT_MEAN, FRAGMENT_SD, FRAGMENT_MIN, FRAGMENT_MAX = 500, 70, 320, 1000
COVERAGE = 60
ERROR_RATE = 0.005
NAME = "tied-origin-copy"

MIXED_SEED = 20261203
MIXED_NAME = "mixed-origin-base"
MIXED_LENGTH = 1500
MIXED_COVERAGE = 1200
MIXED_VARIANT_FRACTION = 0.5

ELEMENT_SEED = 20261204
ELEMENT_NAME = "repeat-element-copy"
ELEMENT_FLANKS = (1200, 1500, 1400, 1300)   # unique sequence before copy A, between copies, after copy C
ELEMENT_IS, ELEMENT_MIDDLE, ELEMENT_BLOCK, ELEMENT_STEP = 700, 1000, 16, 5
ELEMENT_COVERAGE = 60

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def noisy(rng, read):
    """q30-q40 qualities, with ERROR_RATE of bases changed to a wrong base at q15."""
    bases, quals = list(read), []
    for i in range(len(bases)):
        if rng.random() < ERROR_RATE:
            bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
            quals.append(chr(33 + 15))
        else:
            quals.append(chr(33 + rng.randint(30, 40)))
    return "".join(bases), "".join(quals)


def write_genbank(f, name, definition, seq, repeats=()):
    f.write("LOCUS       %-16s %6d bp    DNA     circular SYN 01-DEC-2026\n" % (name, len(seq)))
    f.write("DEFINITION  %s\n" % definition)
    f.write("FEATURES             Location/Qualifiers\n")
    f.write("     source          1..%d\n" % len(seq))
    for start, end, repeat_name in repeats:
        f.write("     repeat_region   %d..%d\n" % (start, end))
        f.write("                     /mobile_element=\"insertion sequence:%s\"\n" % repeat_name)
    f.write("ORIGIN\n")
    s = seq.lower()
    for i in range(0, len(s), 60):
        chunk = s[i:i + 60]
        f.write("%9d %s\n" % (i + 1, " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))))
    f.write("//\n")


def main(out_dir):
    rng = random.Random(SEED)
    seq = [rng.choice("ACGT") for _ in range(LENGTH)]
    origin_span = "".join(seq[-END_PART:] + seq[:START_PART])
    seq[COPY_START - 1:COPY_START - 1 + ORIGIN_SPAN] = list(rc(origin_span))
    ref = "".join(seq)

    mixed_rng = random.Random(MIXED_SEED)
    mixed_ref = "".join(mixed_rng.choice("ACGT") for _ in range(MIXED_LENGTH))
    mixed_variant = mixed_rng.choice([b for b in "ACGT" if b != mixed_ref[0]]) + mixed_ref[1:]

    # Composite element three times; copy A differs at a few bases in the reference only.
    e_rng = random.Random(ELEMENT_SEED)
    def rand(n):
        return "".join(e_rng.choice("ACGT") for _ in range(n))
    is_seq, middle = rand(ELEMENT_IS), rand(ELEMENT_MIDDLE)
    block_at = (ELEMENT_MIDDLE - ELEMENT_BLOCK) // 2
    middle_a = list(middle)
    for i in range(block_at, block_at + ELEMENT_BLOCK, ELEMENT_STEP):
        middle_a[i] = e_rng.choice([b for b in "ACGT" if b != middle[i]])
    middle_a = "".join(middle_a)
    flanks = [rand(n) for n in ELEMENT_FLANKS]
    copy_a, copy = is_seq + middle_a + is_seq, is_seq + middle + is_seq
    element_ref = flanks[0] + copy_a + flanks[1] + copy + flanks[2] + copy + flanks[3]
    element_sample = flanks[0] + copy + flanks[1] + copy + flanks[2] + copy + flanks[3]
    element_repeats = []
    at = len(flanks[0])
    for i in range(3):
        element_repeats.append((at + 1, at + ELEMENT_IS, "ISX"))
        at += ELEMENT_IS + ELEMENT_MIDDLE
        element_repeats.append((at + 1, at + ELEMENT_IS, "ISX"))
        at += ELEMENT_IS + len(flanks[i + 1])

    with open(os.path.join(out_dir, "tied_origin_copy.gbk"), "w") as f:
        write_genbank(f, NAME, "Synthetic circular sequence whose origin region has an inverted copy at %d." % COPY_START, ref)
        write_genbank(f, MIXED_NAME, "Synthetic circular sequence; half the sample has another base at position 1.", mixed_ref)
        write_genbank(f, ELEMENT_NAME, "Synthetic circular sequence with three copies of a composite element; the sample has the other copies' bases at %d positions of the first." % len(range(0, ELEMENT_BLOCK, ELEMENT_STEP)), element_ref, element_repeats)

    pairs = sample_pairs(rng, [ref], LENGTH, COVERAGE)
    rng.shuffle(pairs)
    mixed_pairs = sample_pairs(mixed_rng, [mixed_ref, mixed_variant], MIXED_LENGTH, MIXED_COVERAGE)
    mixed_rng.shuffle(mixed_pairs)
    element_pairs = sample_pairs(e_rng, [element_sample], len(element_sample), ELEMENT_COVERAGE)
    e_rng.shuffle(element_pairs)
    with gzip.open(os.path.join(out_dir, "tied_origin_copy_R1.fastq.gz"), "wt", compresslevel=9) as r1, \
         gzip.open(os.path.join(out_dir, "tied_origin_copy_R2.fastq.gz"), "wt", compresslevel=9) as r2:
        for prefix, these in (("t", pairs), ("m", mixed_pairs), ("e", element_pairs)):
            for i, (s1, q1, s2, q2) in enumerate(these):
                r1.write("@%s%d/1\n%s\n+\n%s\n" % (prefix, i, s1, q1))
                r2.write("@%s%d/2\n%s\n+\n%s\n" % (prefix, i, s2, q2))


def sample_pairs(rng, alleles, seq_length, coverage):
    """2x150 FR pairs around the circle. With two alleles, each fragment is drawn from the second
    with chance MIXED_VARIANT_FRACTION (one allele draws nothing extra from rng)."""
    circles = [a + a[:FRAGMENT_MAX] for a in alleles]   # fragments may wrap the origin
    pairs = []
    n_pairs = seq_length * coverage // (2 * READ)
    for i in range(n_pairs):
        length = int(round(rng.gauss(FRAGMENT_MEAN, FRAGMENT_SD)))
        length = max(FRAGMENT_MIN, min(FRAGMENT_MAX, length))
        start = rng.randint(0, seq_length - 1)
        circle = circles[0]
        if len(circles) > 1 and rng.random() < MIXED_VARIANT_FRACTION:
            circle = circles[1]
        frag = circle[start:start + length]
        s1, q1 = noisy(rng, frag[:READ])
        s2, q2 = noisy(rng, frag[-READ:])
        # Mate 1 is the forward read for half the fragments and the reverse one for the other half,
        # as in a real FR library.
        if rng.random() < 0.5:
            pairs.append((s1, q1, rc(s2), q2[::-1]))
        else:
            pairs.append((rc(s2), q2[::-1], s1, q1))
    return pairs


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__)))
