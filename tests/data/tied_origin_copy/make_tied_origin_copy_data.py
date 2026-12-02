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


def write_genbank(path, seq):
    with open(path, "w") as f:
        f.write("LOCUS       %-16s %6d bp    DNA     circular SYN 01-DEC-2026\n" % (NAME, len(seq)))
        f.write("DEFINITION  Synthetic circular sequence whose origin region has an inverted copy at %d.\n" % COPY_START)
        f.write("FEATURES             Location/Qualifiers\n")
        f.write("     source          1..%d\n" % len(seq))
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
    write_genbank(os.path.join(out_dir, "tied_origin_copy.gbk"), ref)

    circle = ref + ref[:FRAGMENT_MAX]   # fragments may wrap the origin
    pairs = []
    n_pairs = LENGTH * COVERAGE // (2 * READ)
    for i in range(n_pairs):
        length = int(round(rng.gauss(FRAGMENT_MEAN, FRAGMENT_SD)))
        length = max(FRAGMENT_MIN, min(FRAGMENT_MAX, length))
        start = rng.randint(0, LENGTH - 1)
        frag = circle[start:start + length]
        s1, q1 = noisy(rng, frag[:READ])
        s2, q2 = noisy(rng, frag[-READ:])
        # Mate 1 is the forward read for half the fragments and the reverse one for the other half,
        # as in a real FR library.
        if rng.random() < 0.5:
            pairs.append((s1, q1, rc(s2), q2[::-1]))
        else:
            pairs.append((rc(s2), q2[::-1], s1, q1))
    rng.shuffle(pairs)
    with gzip.open(os.path.join(out_dir, "tied_origin_copy_R1.fastq.gz"), "wt", compresslevel=9) as r1, \
         gzip.open(os.path.join(out_dir, "tied_origin_copy_R2.fastq.gz"), "wt", compresslevel=9) as r2:
        for i, (s1, q1, s2, q2) in enumerate(pairs):
            r1.write("@t%d/1\n%s\n+\n%s\n" % (i, s1, q1))
            r2.write("@t%d/2\n%s\n+\n%s\n" % (i, s2, q2))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__)))
