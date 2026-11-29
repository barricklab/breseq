#!/usr/bin/env python3
"""Generate the reference and read pairs for tests/pd_repeat_censoring.

Deterministic (seeded); rerun to regenerate the committed files:
    python3 tests/data/pd_repeat_censoring/make_pd_repeat_censoring_data.py tests/data/pd_repeat_censoring

Reference (pd_repeat_censoring.fna, 20 kb): random sequence with two identical copies of a 1.2-kb
element, A at A_START and B at B_START.

Sample: the reference with a real DELETION of DEL_LENGTH bases starting DEL_OFFSET bases past the end
of copy B. Nothing else differs; in particular the sequence next to copy A is intact.

Reads: 2x150 FR pairs from fragments of about FRAGMENT_MEAN (sd FRAGMENT_SD), tiled across the sample
at about COVERAGE x, with base qualities q30-q40 and ERROR_RATE of bases replaced by a wrong base at q15
(an error-free library leaves the error-rate plot with nothing to draw).

Why this is a test of PD's repeat censoring: a read lying wholly inside either copy matches both, so a
pair with a mate there is not one PD can read. For a point just past copy A those are the pairs whose
far mate reaches into the copy -- the long fragments -- so the pairs left look short, and against the
genome-wide null they read as an insertion. The deletion next to copy B is real, and must still be
found under the corrected null.
"""
import gzip
import os
import random
import sys

SEED = 20261128
LENGTH = 20000
ELEMENT = 1200
A_START, B_START = 5001, 13001
DEL_OFFSET, DEL_LENGTH = 200, 250
READ = 150
FRAGMENT_MEAN, FRAGMENT_SD, FRAGMENT_MIN, FRAGMENT_MAX = 500, 70, 320, 1000
COVERAGE = 60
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


def main(out_dir):
    rng = random.Random(SEED)
    seq = [rng.choice("ACGT") for _ in range(LENGTH)]
    element = [rng.choice("ACGT") for _ in range(ELEMENT)]
    seq[A_START - 1:A_START - 1 + ELEMENT] = element
    seq[B_START - 1:B_START - 1 + ELEMENT] = element
    ref = "".join(seq)

    with open(os.path.join(out_dir, "pd_repeat_censoring.fna"), "w") as f:
        f.write(">pd-repeat-censoring\n")
        for i in range(0, LENGTH, 60):
            f.write(ref[i:i + 60] + "\n")

    del_start = B_START + ELEMENT + DEL_OFFSET          # first deleted base (1-based)
    sample = ref[:del_start - 1] + ref[del_start - 1 + DEL_LENGTH:]

    pairs = []
    n_pairs = len(sample) * COVERAGE // (2 * READ)
    for i in range(n_pairs):
        length = int(round(rng.gauss(FRAGMENT_MEAN, FRAGMENT_SD)))
        length = max(FRAGMENT_MIN, min(FRAGMENT_MAX, length))
        start = rng.randint(1, len(sample) - length + 1)
        frag = sample[start - 1:start - 1 + length]
        s1, q1 = noisy(rng, frag[:READ])
        s2, q2 = noisy(rng, frag[-READ:])
        # Mate 1 is the forward read for half the fragments and the reverse one for the other half,
        # as in a real FR library.
        if rng.random() < 0.5:
            pairs.append((s1, q1, rc(s2), q2[::-1]))
        else:
            pairs.append((rc(s2), q2[::-1], s1, q1))
    rng.shuffle(pairs)
    with gzip.open(os.path.join(out_dir, "pd_repeat_censoring_R1.fastq.gz"), "wt", compresslevel=9) as r1, \
         gzip.open(os.path.join(out_dir, "pd_repeat_censoring_R2.fastq.gz"), "wt", compresslevel=9) as r2:
        for i, (s1, q1, s2, q2) in enumerate(pairs):
            r1.write("@c%d/1\n%s\n+\n%s\n" % (i, s1, q1))
            r2.write("@c%d/2\n%s\n+\n%s\n" % (i, s2, q2))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__)))
