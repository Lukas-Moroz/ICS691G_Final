# This Week 12 tool compares scoring settings on queries with known taxonomy.
# It writes per-rank counts and per-query genus results for the data pipeline.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import argparse
import csv

from classify_asvs import ClassifierSettings, classify_one, load_reference_library
from fasta_tools import read_fasta
from taxonomy_tools import RANKS, read_taxonomy_table

SCORING_SETTINGS = [
    (1, -1, -2),  # textbook
    (2, -3, -5),  # BLAST-like
    (1, -3, -5),  # strict
    (2, -1, -2),  # lenient
    (5, -4, -8),  # EDNAFULL-like
]
COMPARISON_COLUMNS = (
    "match", "mismatch", "gap", "rank", "queries", "correct", "wrong", "unassigned", "percent_correct",
)
DETAIL_COLUMNS = (
    "match", "mismatch", "gap", "query_id", "best_ref_id", "percent_identity",
    "true_genus", "predicted_genus", "genus_result",
)


def rank_result(expected, predicted):
    """Classify a rank as correct, wrong, or unassigned against its truth name."""
    if not predicted:
        return "unassigned"
    if predicted == expected:
        return "correct"
    return "wrong"


def score_setting(scoring, queries, truth, library, details_writer):
    """Classify queries under one scoring setting and return a result count per rank."""
    settings = ClassifierSettings(*scoring)
    counts = {}
    for rank in RANKS:
        counts[rank] = {"correct": 0, "wrong": 0, "unassigned": 0}

    for query_id, query in queries:
        classification = classify_one(query_id, query, library, settings)
        taxonomy = truth[query_id]
        for rank, expected in zip(RANKS, taxonomy):
            predicted = classification[rank]
            outcome = rank_result(expected, predicted)
            counts[rank][outcome] += 1
            if rank == "genus":
                details_writer.writerow((
                    *scoring, query_id, classification["best_ref_id"], classification["percent_identity"],
                    expected, predicted, outcome,
                ))
    return counts


def write_comparison(comparison_writer, scoring, counts, total):
    """Write and print one summary row per rank for the given scoring setting."""
    for rank in RANKS:
        correct = counts[rank]["correct"]
        wrong = counts[rank]["wrong"]
        unassigned = counts[rank]["unassigned"]
        percent = 100.0 * correct / total
        comparison_writer.writerow((*scoring, rank, total, correct, wrong, unassigned, percent))
        match, mismatch, gap = scoring
        print(f"{match:5} {mismatch:8} {gap:4}  {rank:8} {correct:7} {wrong:5} {unassigned:10} {percent:9.1f}%")


def evaluate(queries, truth, library, settings, folder, marker):
    """Write both result tables for the requested marker and scoring settings."""
    if not queries:
        raise ValueError("The query FASTA is empty")
    for query_id, sequence in queries:
        if query_id not in truth:
            raise ValueError(f"Missing truth row for {query_id!r}")

    folder.mkdir(parents=True, exist_ok=True)
    comparison_path = folder / f"{marker}_parameter_comparison.tsv"
    detail_path = folder / f"{marker}_query_details.tsv"
    with (
        comparison_path.open("w", encoding="utf-8", newline="") as comparison_file,
        detail_path.open("w", encoding="utf-8", newline="") as detail_file,
    ):
        comparison_writer = csv.writer(comparison_file, delimiter="\t", lineterminator="\n")
        details_writer = csv.writer(detail_file, delimiter="\t", lineterminator="\n")
        comparison_writer.writerow(COMPARISON_COLUMNS)
        details_writer.writerow(DETAIL_COLUMNS)
        print(f"{marker}: {len(queries)} queries")
        print("match mismatch  gap  rank     correct wrong unassigned   correct")
        for scoring in settings:
            counts = score_setting(scoring, queries, truth, library, details_writer)
            write_comparison(comparison_writer, scoring, counts, len(queries))


def main():
    """Parse the shared evaluator CLI and run the requested scoring settings."""
    parser = argparse.ArgumentParser(description="Compare scoring settings on held-out queries.")
    parser.add_argument("--library-fasta", type=Path, required=True)
    parser.add_argument("--library-taxonomy", type=Path, required=True)
    parser.add_argument("--queries", type=Path, required=True)
    parser.add_argument("--truth", type=Path, required=True)
    parser.add_argument("--marker", choices=("COI", "ITS2", "16S"), required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    parser.add_argument("--fast", action="store_true")
    parser.add_argument("--max-settings", type=int)
    args = parser.parse_args()
    try:
        if args.max_settings is not None and args.max_settings < 1:
            raise ValueError("Maximum settings must be positive")
        library = load_reference_library(args.library_fasta, args.library_taxonomy, args.fast)
        queries = read_fasta(args.queries)
        truth = read_taxonomy_table(args.truth, id_column="query_id")
        evaluate(queries, truth, library, SCORING_SETTINGS[:args.max_settings], args.output_folder, args.marker)
    except (ImportError, OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
