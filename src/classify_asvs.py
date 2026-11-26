# This classifier assigns a taxonomic name to each ASV by scoring it against
# the reference library, then writes the shared classifications table.

import argparse
import csv
import fcntl
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

from fasta_tools import read_fasta, reverse_complement
from smith_waterman import align, best_score_only, check_scoring
from taxonomy_tools import (
    DEFAULT_IDENTITY_CUTOFFS,
    RANKS,
    common_ancestor,
    lowest_named_rank,
    read_taxonomy_table,
    trim_by_identity,
)

CLASSIFICATION_COLUMNS = (
    "asv_id", "best_ref_id", "n_tied_refs", "strand", "score", "percent_identity",
    "query_coverage", "alignment_length", *RANKS, "lowest_rank", "match", "mismatch", "gap",
)


@dataclass(frozen=True)
class ClassifierSettings:
    """Set the alignment scores, minimum percent coverage, and strand policy."""

    match: int = 2
    mismatch: int = -3
    gap: int = -5
    min_coverage: float = 80
    both_strands: bool = False

    def __post_init__(self):
        """Check that scoring and coverage are usable before classifying any reads."""
        check_scoring(self.match, self.mismatch, self.gap)
        if not 0 <= self.min_coverage <= 100:
            raise ValueError("Minimum coverage must be between 0 and 100")

    @property
    def scoring(self):
        """Return the three arguments shared by the alignment routines."""
        return self.match, self.mismatch, self.gap


@dataclass
class ReferenceLibrary:
    """Keep the ordered reference sequences together with their taxonomies."""

    records: list
    taxonomy_by_id: dict
    score_sequences: list
    score_only: Callable
    encode_query: Callable


def load_reference_library(fasta_path, taxonomy_path, fast=False):
    """Read and validate the two reference files before any queries are scored."""
    records = read_fasta(fasta_path)
    taxonomy_by_id = read_taxonomy_table(taxonomy_path)
    missing_ids = []
    for reference_id, sequence in records:
        if reference_id not in taxonomy_by_id:
            missing_ids.append(reference_id)
            if len(missing_ids) == 5:
                break
    if missing_ids:
        raise ValueError("References missing taxonomy rows (first 5): " + ", ".join(missing_ids))
    if not records:
        raise ValueError("The reference FASTA is empty")
    return prepare_reference_library(records, taxonomy_by_id, fast)


def prepare_reference_library(records, taxonomy_by_id, fast):
    """Prepare reference sequences once for the selected score-only engine."""
    score_sequences = []
    if fast:
        from smith_waterman_fast import best_score_only_fast, encode_sequence

        for reference_id, sequence in records:
            score_sequences.append(encode_sequence(sequence))
        return ReferenceLibrary(records, taxonomy_by_id, score_sequences, best_score_only_fast, encode_sequence)

    for reference_id, sequence in records:
        score_sequences.append(sequence)
    return ReferenceLibrary(records, taxonomy_by_id, score_sequences, best_score_only, str)


def find_best_hits(query, library, settings):
    """Return the best score, tied reference positions, and first hit's query strand."""
    score_query = library.encode_query(query)
    reverse_query = reverse_score_query = None
    if settings.both_strands:
        reverse_query = reverse_complement(query)
        reverse_score_query = library.encode_query(reverse_query)

    scoring = settings.scoring
    best_score = -1
    best_strand = "+"
    tied_positions = []
    for position, sequence in enumerate(library.score_sequences):
        score = library.score_only(score_query, sequence, *scoring)
        strand = "+"
        if reverse_score_query is not None:
            reverse_score = library.score_only(reverse_score_query, sequence, *scoring)
            if reverse_score > score:
                score = reverse_score
                strand = "-"
        if score > best_score:
            best_score = score
            best_strand = strand
            tied_positions = []
        if score == best_score:
            tied_positions.append(position)
    if best_strand == "-":
        return best_score, tied_positions, best_strand, reverse_query
    return best_score, tied_positions, best_strand, query


def names_for_hits(library, tied_positions, identity, coverage, min_coverage):
    """Apply the coverage, shared-ancestor, and identity rules to tied references."""
    if coverage < min_coverage:
        return [""] * len(RANKS)
    taxonomies = []
    for position in tied_positions:
        reference_id, sequence = library.records[position]
        taxonomies.append(library.taxonomy_by_id[reference_id])
    return trim_by_identity(common_ancestor(taxonomies), identity, DEFAULT_IDENTITY_CUTOFFS)


def classify_one(asv_id, query, library, settings=ClassifierSettings()):
    """Return a classification row for one ASV using a loaded reference library."""
    score, tied_positions, strand, oriented_query = find_best_hits(query, library, settings)
    best_ref_id, best_sequence = library.records[tied_positions[0]]
    alignment = align(oriented_query, best_sequence, *settings.scoring)
    coverage = 0.0
    if query:
        coverage = 100.0 * (alignment.end1 - alignment.start1) / len(query)
    names = names_for_hits(
        library, tied_positions, alignment.percent_identity, coverage, settings.min_coverage
    )
    return dict(zip(CLASSIFICATION_COLUMNS, (
        asv_id, best_ref_id, len(tied_positions), strand, score, alignment.percent_identity,
        coverage, alignment.alignment_length, *names, lowest_named_rank(names), *settings.scoring,
    )))


def read_completed_ids(output_file):
    """Read previously saved ASV IDs from an opened classification table."""
    output_file.seek(0)
    rows = csv.reader(output_file, delimiter="\t")
    header = next(rows, None)
    if header is None:
        return None
    if header != list(CLASSIFICATION_COLUMNS):
        raise ValueError(f"{output_file.name}: expected the classifications header")

    completed_ids = set()
    for row in rows:
        if len(row) != len(CLASSIFICATION_COLUMNS):
            raise ValueError(f"{output_file.name}, line {rows.line_num}: incomplete classification row")
        completed_ids.add(row[0])
    return completed_ids


def classify_asvs(asvs, library, output_path, settings, limit=None):
    """Append and flush each new classification, processing up to limit unfinished ASVs."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("a+", encoding="utf-8", newline="") as output_file:
        # Hold the lock from the resume check through writing so concurrent runs
        # cannot both decide to write the same ASV.
        fcntl.flock(output_file, fcntl.LOCK_EX)
        completed_ids = read_completed_ids(output_file)
        writer = csv.DictWriter(output_file, CLASSIFICATION_COLUMNS, delimiter="\t", lineterminator="\n")
        if completed_ids is None:
            completed_ids = set()
            writer.writeheader()
            output_file.flush()

        written = 0
        for asv_id, query in asvs:
            if limit is not None and written >= limit:
                break
            if asv_id in completed_ids:
                continue
            started = perf_counter()
            writer.writerow(classify_one(asv_id, query, library, settings))
            output_file.flush()
            completed_ids.add(asv_id)
            written += 1
            print(f"{asv_id}: {perf_counter() - started:.3f} seconds", flush=True)


def main():
    """Parse the classifier's shared CLI and report input and output errors."""
    parser = argparse.ArgumentParser(description="Classify each ASV by local sequence alignment.")
    parser.add_argument("--asvs", required=True, type=Path)
    parser.add_argument("--reference-fasta", required=True, type=Path)
    parser.add_argument("--reference-taxonomy", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--match", type=int, default=2)
    parser.add_argument("--mismatch", type=int, default=-3)
    parser.add_argument("--gap", type=int, default=-5)
    parser.add_argument("--min-coverage", type=float, default=80)
    parser.add_argument("--both-strands", action="store_true")
    parser.add_argument("--fast", action="store_true")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    try:
        if args.limit is not None and args.limit < 0:
            raise ValueError("Limit must be zero or greater")
        settings = ClassifierSettings(args.match, args.mismatch, args.gap, args.min_coverage, args.both_strands)
        library = load_reference_library(args.reference_fasta, args.reference_taxonomy, args.fast)
        classify_asvs(read_fasta(args.asvs), library, args.output, settings, args.limit)
    except (ImportError, OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
