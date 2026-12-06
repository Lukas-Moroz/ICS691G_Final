# Step 08. Classify observed ASVs with Smith–Waterman
# Reads ASV sequences and the matching marker's reference library.
# Writes data/processed/<MARKER>/classifications.tsv and adds a line to results/benchmark.tsv.
#
# Each row is saved as soon as its ASV is done, so a stopped run picks up where it left off.
# (Delete the output file to start over, e.g. after changing --match/--mismatch/--gap.)
#
# On Koa the ASVs are split into parts that run at the same time (scripts/koa_classify.slurm):
#   --part 3 --parts 20   classifies every 20th ASV starting at the 4th, into parts/part_03.tsv
#   --merge               joins all parts into classifications.tsv once every part is done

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
BENCHMARK_COLUMNS = ["marker", "part", "asvs", "asv_bases", "references", "reference_bases", "grid_cells",
                     "minutes", "peak_memory_mb", "cpu_cores"]


def peak_memory_mb():
    """Largest amount of memory this program has used so far, in MB."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return peak / 1_000_000  # macOS reports bytes
    return peak / 1_000  # Linux reports kilobytes


def append_line(path, columns, row):
    """Add one row to a table, writing the header first if the file is new."""
    path.parent.mkdir(parents=True, exist_ok=True)
    new_file = not path.exists()
    with open(path, "a", encoding="utf-8") as file:
        if new_file:
            file.write("\t".join(columns) + "\n")
        values = []
        for column in columns:
            values.append(str(row[column]))
        file.write("\t".join(values) + "\n")


def merge_parts(marker, asvs):
    """Join parts/part_*.tsv into classifications.tsv, in ASV order. Stops if any ASV is missing."""
    folder = PROJECT / "data" / "processed" / marker
    row_of_asv = {}
    for part_file in sorted((folder / "parts").glob("part_*.tsv")):
        for row in read_tsv(part_file):
            row_of_asv[row["asv_id"]] = row
    rows = []
    missing = 0
    for asv_id, sequence in asvs:
        if asv_id in row_of_asv:
            rows.append(row_of_asv[asv_id])
        else:
            missing = missing + 1
    if missing > 0:
        sys.exit(f"{marker}: {missing} of {len(asvs)} ASVs are not classified yet. Re-run the unfinished parts.")
    write_tsv(folder / "classifications.tsv", COLUMNS, rows)
    print(f"{marker}: merged {len(rows)} ASVs into classifications.tsv")


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    parser.add_argument("--top", type=int, default=0, help="only the N most common ASVs (0 = all)")
    parser.add_argument("--part", type=int, default=0, help="which part to run, counting from 0")
    parser.add_argument("--parts", type=int, default=1, help="how many parts the ASVs are split into")
    parser.add_argument("--merge", action="store_true", help="join finished parts into one table")
    parser.add_argument("--match", type=int, default=1)  # Week 12 choice (results/week12/); the checkpoint used 2
    parser.add_argument("--mismatch", type=int, default=-3)
    parser.add_argument("--gap", type=int, default=-5)
    args = parser.parse_args()

    # 1. Load the ASVs and pick this run's share of them.
    started = time.time()
    folder = PROJECT / "data" / "processed" / args.marker
    asvs = read_fasta(folder / "asv_sequences.fasta")
    if not asvs:
        parser.error(f"No ASVs found for {args.marker}. Check that the input FASTA is available locally.")
    if args.top > 0:
        asvs = asvs[:args.top]  # ASV0001 has the most reads, so the first N are the top N
    if args.merge:
        merge_parts(args.marker, asvs)
        return

    output = folder / "classifications.tsv"
    if args.parts > 1:
        output = folder / "parts" / f"part_{args.part:02d}.tsv"
        my_share = []
        for k in range(len(asvs)):
            if k % args.parts == args.part:  # deal the ASVs out like cards, so each part gets common and rare ones
                my_share.append(asvs[k])
        asvs = my_share

    # Skip ASVs that an earlier, stopped run already finished. A run killed mid-write can
    # leave a cut-off last line, so keep only complete rows and write the file back.
    done = set()
    if output.exists():
        complete = []
        for row in read_tsv(output):
            if row["lowest_rank"] in RANKS or row["lowest_rank"] == "unassigned":
                complete.append(row)
                done.add(row["asv_id"])
        write_tsv(output, COLUMNS, complete)
    to_do = []
    for asv_id, sequence in asvs:
        if asv_id not in done:
            to_do.append((asv_id, sequence))
    print(f"{args.marker}: {len(to_do)} ASVs to classify ({len(done)} already done)")
    if not to_do:
        return

    refs = load_references(PROJECT / "data" / "reference" / args.marker)
    print(f"{args.marker}: against {len(refs['ids'])} references", flush=True)

    # 2. Classify each ASV and save its row straight away.
    for asv_id, sequence in to_do:
        row = classify(sequence, refs, args.match, args.mismatch, args.gap)
        row["asv_id"] = asv_id
        append_line(output, COLUMNS, row)
        print(asv_id, row["lowest_rank"], row["percent_identity"], row["family"], row["genus"], flush=True)

    # 3. Record the input size, runtime, and peak memory of this run.
    asv_letters = 0
    for asv_id, sequence in to_do:
        asv_letters = asv_letters + len(sequence)
    part = "all"
    if args.parts > 1:
        part = f"{args.part}/{args.parts}"
    benchmark = {"marker": args.marker, "part": part, "asvs": len(to_do), "asv_bases": asv_letters,
                 "references": len(refs["ids"]), "reference_bases": len(refs["library"]),
                 "grid_cells": asv_letters * len(refs["library"]),
                 "minutes": round((time.time() - started) / 60, 2), "peak_memory_mb": round(peak_memory_mb()),
                 "cpu_cores": os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count())}  # Koa: cores given to this job
    print(benchmark)
    append_line(PROJECT / "results" / "benchmark.tsv", BENCHMARK_COLUMNS, benchmark)


if __name__ == "__main__":
    main()
