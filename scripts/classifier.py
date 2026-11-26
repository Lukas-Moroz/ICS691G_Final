# ASV classification
# Takes one ASV and an encoded reference library.
# Returns the best score, alignment evidence, and the supported taxonomy.

import numpy

from smith_waterman import align, encode, score_all
from tools import read_fasta

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
IDENTITY_NEEDED = {"phylum": 75, "class": 80, "order": 85, "family": 90, "genus": 95, "species": 98}
MIN_COVERAGE = 80


# Read and encode the reference library
def load_references(folder):
    """Read a marker's reference.fasta and reference_taxonomy.tsv.
    Returns a dictionary with the ids, sequences, names, and the encoded library."""
    records = read_fasta(folder / "reference.fasta")
    names_by_id = {}
    with open(folder / "reference_taxonomy.tsv", encoding="utf-8") as file:
        file.readline()  # header
        for line in file:
            fields = line.rstrip("\n").split("\t")
            names_by_id[fields[0]] = fields[1:]

    ids = []
    sequences = []
    starts = numpy.zeros(len(records), dtype=numpy.int64)
    ends = numpy.zeros(len(records), dtype=numpy.int64)
    position = 0
    for k in range(len(records)):
        ids.append(records[k][0])
        sequences.append(records[k][1])
        starts[k] = position
        position = position + len(records[k][1])
        ends[k] = position
    # All references end to end in one long array of numbers (fast for numba).
    library = encode("".join(sequences))
    return {"ids": ids, "sequences": sequences, "names_by_id": names_by_id,
            "library": library, "starts": starts, "ends": ends}


def shared_names(list_of_names):
    """Keep each rank only while every tied reference has the same name there."""
    shared = [""] * len(RANKS)
    for r in range(len(RANKS)):
        first = list_of_names[0][r]
        for names in list_of_names:
            if names[r] != first:
                return shared
        if first == "":
            return shared
        shared[r] = first
    return shared


def classify(asv_sequence, refs, match=2, mismatch=-3, gap=-5, skip=-1):
    """Classify one ASV. `skip` is a reference index to ignore (used when testing on
    references themselves). Returns one row for the classifications table."""
    # 1. Score every reference and keep all top hits.
    scores = score_all(encode(asv_sequence), refs["library"], refs["starts"], refs["ends"],
                       match, mismatch, gap)
    if skip >= 0:
        scores[skip] = -1
    best = scores.max()
    tied = numpy.flatnonzero(scores == best)

    # 2. Trace one top hit to measure identity and coverage.
    first = tied[0]
    alignment = align(asv_sequence, refs["sequences"][first], match, mismatch, gap)
    coverage = 100.0 * (alignment["end1"] - alignment["start1"]) / len(asv_sequence)

    # 3. Find the shared taxonomy and apply the identity and coverage cutoffs.
    tied_names = []
    for k in tied:
        tied_names.append(refs["names_by_id"][refs["ids"][k]])
    names = shared_names(tied_names)

    if coverage < MIN_COVERAGE:
        names = [""] * len(RANKS)
    for r in range(1, len(RANKS)):
        if alignment["identity"] < IDENTITY_NEEDED[RANKS[r]]:
            for lower in range(r, len(RANKS)):
                names[lower] = ""
            break

    row = {"best_ref_id": refs["ids"][first], "n_tied_refs": len(tied), "score": int(best),
           "percent_identity": round(alignment["identity"], 1), "query_coverage": round(coverage, 1)}
    lowest = "unassigned"
    for r in range(len(RANKS)):
        row[RANKS[r]] = names[r]
        if names[r] != "":
            lowest = RANKS[r]
    row["lowest_rank"] = lowest
    return row
