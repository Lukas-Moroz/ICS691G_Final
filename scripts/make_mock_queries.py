# This script creates a small reference library and known-answer queries for
# Week 12. It holds out each reference used to make a query.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import argparse
import csv
import random

from classify_asvs import load_reference_library
from fasta_tools import write_fasta
from smith_waterman import BASES
from taxonomy_tools import RANKS

GENUS = RANKS.index("genus")
SPECIES = RANKS.index("species")


def group_references(library):
    """Group the ordered reference records by their named genus and its lineage."""
    by_genus = {}
    for reference_id, sequence in library.records:
        taxonomy = library.taxonomy_by_id[reference_id]
        if taxonomy[GENUS]:
            genus = tuple(taxonomy[:GENUS + 1])
            by_genus.setdefault(genus, []).append((reference_id, sequence))
    return by_genus


def eligible_genera(by_genus, taxonomy_by_id):
    """Return genera with at least three references named to species."""
    named_counts = {}
    for genus, records in by_genus.items():
        named_count = 0
        for reference_id, sequence in records:
            if taxonomy_by_id[reference_id][SPECIES]:
                named_count += 1
        if named_count >= 3:
            named_counts[genus] = named_count
    return named_counts


def choose_sources(by_genus, taxonomy_by_id, chosen_genera, named_counts, query_count, generator):
    """Sample distinct sources while leaving a named relative of each source in the library."""
    candidates = []
    bases = set(BASES)
    for genus in chosen_genera:
        for reference_id, sequence in by_genus[genus]:
            # The references can contain IUPAC letters. ASV-like queries need A/C/G/T.
            if taxonomy_by_id[reference_id][SPECIES] and set(sequence) <= bases:
                candidates.append((genus, reference_id, sequence))

    generator.shuffle(candidates)
    sources = []
    remaining = dict(named_counts)
    for genus, reference_id, sequence in candidates:
        if remaining[genus] > 1:
            sources.append((reference_id, sequence))
            remaining[genus] -= 1
            if len(sources) == query_count:
                return sources
    raise ValueError(f"Only {len(sources)} queries can be held out from the sampled genera")


def substitute_bases(sequence, substitution_rate, generator):
    """Copy a sequence and substitute the nearest whole number of requested bases."""
    letters = list(sequence)
    count = round(len(letters) * substitution_rate)
    for position in generator.sample(range(len(letters)), count):
        letters[position] = generator.choice(BASES.replace(letters[position], ""))
    return "".join(letters)


def make_mock_data(library, genus_count, query_count, substitution_rate, seed):
    """Build the held-out query records, their truth rows, and the mini library."""
    if genus_count < 1 or query_count < 1 or not 0 <= substitution_rate <= 1:
        raise ValueError("Genera and queries must be positive and substitution rate must be between 0 and 1")

    generator = random.Random(seed)
    by_genus = group_references(library)
    named_counts = eligible_genera(by_genus, library.taxonomy_by_id)
    if genus_count > len(named_counts):
        raise ValueError(f"Requested {genus_count} genera but only {len(named_counts)} have three named references")
    chosen_genera = generator.sample(list(named_counts), genus_count)
    sources = choose_sources(by_genus, library.taxonomy_by_id, chosen_genera, named_counts, query_count, generator)

    queries = []
    truth = {}
    hidden_ids = set()
    for position, (reference_id, sequence) in enumerate(sources, start=1):
        query_id = f"query_{position}"
        queries.append((query_id, substitute_bases(sequence, substitution_rate, generator)))
        truth[query_id] = library.taxonomy_by_id[reference_id]
        hidden_ids.add(reference_id)

    mini_library = []
    for genus in chosen_genera:
        for reference_id, sequence in by_genus[genus]:
            if reference_id not in hidden_ids:
                mini_library.append((reference_id, sequence))
    return mini_library, queries, truth


def write_taxonomy(path, id_column, records, taxonomy_by_id):
    """Write one seven-rank taxonomy row for each sequence record in its file order."""
    with path.open("w", encoding="utf-8", newline="") as taxonomy_file:
        writer = csv.writer(taxonomy_file, delimiter="\t", lineterminator="\n")
        writer.writerow((id_column, *RANKS))
        for record_id, sequence in records:
            writer.writerow((record_id, *taxonomy_by_id[record_id]))


def main():
    """Read the shared CLI and write the library, query, and truth files."""
    parser = argparse.ArgumentParser(description="Make held-out queries with known taxonomy.")
    parser.add_argument("--reference-fasta", type=Path, required=True)
    parser.add_argument("--reference-taxonomy", type=Path, required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    parser.add_argument("--genera", type=int, default=200)
    parser.add_argument("--queries", type=int, default=50)
    parser.add_argument("--substitution-rate", type=float, default=0.01)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    try:
        library = load_reference_library(args.reference_fasta, args.reference_taxonomy)
        mini_library, queries, truth = make_mock_data(
            library, args.genera, args.queries, args.substitution_rate, args.seed
        )
        folder = args.output_folder
        folder.mkdir(parents=True, exist_ok=True)
        write_fasta(mini_library, folder / "mini_library.fasta")
        write_taxonomy(folder / "mini_library.tsv", "ref_id", mini_library, library.taxonomy_by_id)
        write_fasta(queries, folder / "queries.fasta")
        write_taxonomy(folder / "truth.tsv", "query_id", queries, truth)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(f"Wrote {len(queries)} held-out queries and {len(mini_library)} reference sequences.")


if __name__ == "__main__":
    main()
