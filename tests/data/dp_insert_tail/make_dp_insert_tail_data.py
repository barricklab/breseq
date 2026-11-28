#!/usr/bin/env python3
"""Generate the reference and read pairs for tests/dp_insert_tail_background.

Deterministic (seeded); rerun to regenerate the committed files:
    python3 tests/data/dp_insert_tail/make_dp_insert_tail_data.py tests/data/dp_insert_tail

The shape of a MiSeq 2x300 library whose fragments are mostly shorter than two reads (SRR21198993,
Tolypothrix PCC 7712), scaled down: 2x150 FR pairs with fragments of about 250 bp, so the mates
overlap and almost no pair has a gap a breakpoint could hide in -- which is what leaves DP's skew test
without power (expected concordant crossing well under --discordant-pair-minimum-crossing). On top of
that, TAIL_PAIRS ordinary fragments of TAIL_MIN-TAIL_MAX bp, placed at random: discordant only
because they are longer than the cutoff. Nothing in the sample differs from the reference, so every
DP item these reads produce is a chance cluster of tail pairs.

The reference is 12 kb so that it has fewer than kPairDistanceMinimumRegions (20) regions of
kPairDistanceMinimumRegionSize (1 kb): the heavy-tail rule in coverage_distribution.cpp then leaves
the cutoff where the MAD rule put it instead of moving it out past the tail. In a real genome that
rule caps the tail beyond the cutoff at 0.1% of pairs, so reaching the same density of chance
clusters there takes a library of several hundred-fold coverage.

Base qualities q30-q40, with ERROR_RATE of bases replaced by a wrong base at q15 (an error-free
library leaves the error-rate plot with nothing to draw).
"""
import gzip
import os
import random
import sys

# The seed and TAIL_PAIRS were chosen together. Denser tails (45 pairs here) give the edge-weight fit
# weight-1 and weight-2 edges, and it then raises its floor past every chance cluster by itself. Most
# sparser draws form no cluster that survives placement. Seed 4 at 33 pairs is in the regime of the
# real library: the fit is left at its floor of 2 pairs, and one 5-pair chance cluster is tested.
SEED = 4
LENGTH = 12000
READ = 150
FRAGMENT_MEAN, FRAGMENT_SD, FRAGMENT_MIN, FRAGMENT_MAX = 250, 20, 180, 330
COVERAGE = 100
TAIL_PAIRS = 33
TAIL_MIN, TAIL_MAX = 600, 800
ERROR_RATE = 0.005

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


def pair(rng, seq, start, length):
    frag = seq[start - 1:start - 1 + length]
    s1, q1 = noisy(rng, frag[:READ])
    s2, q2 = noisy(rng, frag[-READ:])
    return (s1, q1, rc(s2), q2[::-1])


def main(out_dir):
    rng = random.Random(SEED)
    seq = "".join(rng.choice("ACGT") for _ in range(LENGTH))

    with open(os.path.join(out_dir, "dp_insert_tail.fna"), "w") as f:
        f.write(">dp-insert-tail\n")
        for i in range(0, LENGTH, 60):
            f.write(seq[i:i + 60] + "\n")

    pairs = []
    n_pairs = LENGTH * COVERAGE // (2 * READ)
    for i in range(n_pairs):
        length = int(round(rng.gauss(FRAGMENT_MEAN, FRAGMENT_SD)))
        length = max(FRAGMENT_MIN, min(FRAGMENT_MAX, length))
        pairs.append(pair(rng, seq, rng.randint(1, LENGTH - length + 1), length))

    # Kept a read length clear of either end, so no tail pair sits where an end would censor it.
    for i in range(TAIL_PAIRS):
        length = rng.randint(TAIL_MIN, TAIL_MAX)
        pairs.append(pair(rng, seq, rng.randint(READ + 1, LENGTH - length - READ), length))

    rng.shuffle(pairs)
    with gzip.open(os.path.join(out_dir, "dp_insert_tail_R1.fastq.gz"), "wt", compresslevel=9) as r1, \
         gzip.open(os.path.join(out_dir, "dp_insert_tail_R2.fastq.gz"), "wt", compresslevel=9) as r2:
        for i, (s1, q1, s2, q2) in enumerate(pairs):
            r1.write("@t%d/1\n%s\n+\n%s\n" % (i, s1, q1))
            r2.write("@t%d/2\n%s\n+\n%s\n" % (i, s2, q2))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__)))
