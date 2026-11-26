# Step 08. Classify observed ASVs with Smith–Waterman
# Reads ASV sequences and the matching marker's reference library.
# Writes data/processed/<MARKER>/classifications.tsv and results/benchmark.tsv.

import argparse
import os
import resource
import sys
import time
from pathlib import Path

from classifier import RANKS, classify, load_references
from tools import read_fasta, read_tsv, write_tsv

PROJECT = Path(__file__).resolve().parent.parent
COLUMNS = (["asv_id", "best_ref_id", "n_tied_refs", "score", "percent_identity", "query_coverage"]
           + RANKS + ["lowest_rank"])


def peak_memory_mb():
    """Largest amount of memory this program has used so far, in MB."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return peak / 1_000_000  # macOS reports bytes
    return peak / 1_000  # Linux reports kilobytes


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    parser.add_argument("--top", type=int, default=0, help="only the N most common ASVs (0 = all)")
    parser.add_argument("--match", type=int, default=2)
    parser.add_argument("--mismatch", type=int, default=-3)
    parser.add_argument("--gap", type=int, default=-5)
    args = parser.parse_args()

    # 1. Load the ASVs and the reference library for this marker.
    started = time.time()
    asvs = read_fasta(PROJECT / "data" / "processed" / args.marker / "asv_sequences.fasta")
    if not asvs:
        parser.error(f"No ASVs found for {args.marker}. Check that the input FASTA is available locally.")
    if args.top > 0:
        asvs = asvs[:args.top]  # ASV0001 has the most reads, so the first N are the top N
    refs = load_references(PROJECT / "data" / "reference" / args.marker)
    print(args.marker + ": " + str(len(asvs)) + " ASVs against " + str(len(refs["ids"])) + " references")

    # 2. Classify each ASV and save the resulting table.
    rows = []
    for asv_id, sequence in asvs:
        row = classify(sequence, refs, args.match, args.mismatch, args.gap)
        row["asv_id"] = asv_id
        rows.append(row)
        print(asv_id, row["lowest_rank"], row["percent_identity"], row["family"], row["genus"], flush=True)
    write_tsv(PROJECT / "data" / "processed" / args.marker / "classifications.tsv", COLUMNS, rows)

    # 3. Record the input size, runtime, and peak memory.
    asv_letters = 0
    for asv_id, sequence in asvs:
        asv_letters = asv_letters + len(sequence)
    minutes = (time.time() - started) / 60
    benchmark = {"marker": args.marker, "asvs": len(asvs), "asv_bases": asv_letters,
                 "references": len(refs["ids"]), "reference_bases": len(refs["library"]),
                 "grid_cells": asv_letters * len(refs["library"]),
                 "minutes": round(minutes, 2), "peak_memory_mb": round(peak_memory_mb()),
                 "cpu_cores": os.cpu_count()}
    print(benchmark)
    benchmark_file = PROJECT / "results" / "benchmark.tsv"
    old_rows = []
    if benchmark_file.exists():
        old_rows = read_tsv(benchmark_file)
    write_tsv(benchmark_file, list(benchmark.keys()), old_rows + [benchmark])


if __name__ == "__main__":
    main()
