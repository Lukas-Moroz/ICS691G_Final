# This script times both score-only aligners on synthetic COI- and 16S-sized
# inputs and estimates what one full reference search would take.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import argparse
import random
from time import perf_counter

from smith_waterman import best_score_only
from smith_waterman_fast import best_score_only_fast, encode_sequence

MARKER_SIZES = [("COI", 157, 181, 739_345), ("16S", 253, 253, 313_734)]


def make_sequence(generator, length):
    """Return length synthetic DNA letters drawn using the seeded generator."""
    letters = []
    for position in range(length):
        letters.append(generator.choice("ACGT"))
    return "".join(letters)


def average_seconds(score_only, seq1, seq2, repeats):
    """Time repeated scores on an input pair and return mean seconds per score."""
    started = perf_counter()
    for repeat in range(repeats):
        score_only(seq1, seq2)
    return (perf_counter() - started) / repeats


def main():
    """Print score timings and per-ASV estimates for both marker sizes."""
    parser = argparse.ArgumentParser(description="Benchmark Python and Numba Smith-Waterman scores.")
    parser.add_argument("--quick", action="store_true", help="time fewer repetitions")
    args = parser.parse_args()
    slow_repeats, fast_repeats = 50, 2000
    if args.quick:
        slow_repeats, fast_repeats = 3, 100

    generator = random.Random(1)
    # Numba compiles on the first call, so warm it up before measuring.
    warmup = encode_sequence("ACGT")
    best_score_only_fast(warmup, warmup)

    print("Marker   Input       References   Python ms   Numba ms   Python hours   Numba hours")
    for marker, query_size, ref_size, reference_count in MARKER_SIZES:
        seq1 = make_sequence(generator, query_size)
        seq2 = make_sequence(generator, ref_size)
        slow = average_seconds(best_score_only, seq1, seq2, slow_repeats)
        fast = average_seconds(best_score_only_fast, encode_sequence(seq1), encode_sequence(seq2), fast_repeats)
        print(
            f"{marker:6}   {query_size:3}x{ref_size:<3}   {reference_count:10,}   "
            f"{1000 * slow:9.3f}   {1000 * fast:8.3f}   "
            f"{slow * reference_count / 3600:12.3f}   {fast * reference_count / 3600:11.3f}"
        )


if __name__ == "__main__":
    main()
