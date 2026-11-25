"""
11_link_results_to_birds.py — Week 13 checkpoint: link each identified ASV to the birds it came from.

WHAT THIS SCRIPT DOES
    It joins three tables, matching the shared columns:
        demo_birds.tsv                 which bird: species, island, guild, native status
        asv_counts.tsv                 which ASVs are in which bird, and how many reads
        <MARKER>_classifications.tsv   what each ASV is (Smith-Waterman's answer)
    into one table with one row per (bird, marker, ASV):
        results/checkpoint/bird_asv_taxonomy.tsv
    That table is the checkpoint deliverable "classifying real ASVs and linking results to
    individual birds". For example: bird 1821-21340-16S (ʻApapane, Kauaʻi, nectarivore,
    native) has 18,945 reads of COI_ASV0001, which Smith-Waterman identified as ...

    percent_of_bird_reads = this ASV's reads / ALL of that bird's reads for that marker x 100.
    It shows how big a part of the bird's sample the ASV is.

HOW TO RUN IT (from the project folder; needs scripts 09 and 10 to have run)
    .venv/bin/python scripts/11_link_results_to_birds.py
    .venv/bin/python scripts/11_link_results_to_birds.py --smoke-test
"""

import argparse
from pathlib import Path

from table_tools import read_tsv, write_tsv

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
MARKERS = ["COI", "ITS2", "16S"]
RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
BIRD_COLUMNS = ["sample_name", "species_common", "species_code", "island", "foraging_guild", "native_status"]
LINKED_COLUMNS = (BIRD_COLUMNS
                  + ["marker", "asv_id", "reads", "percent_of_bird_reads", "best_ref_id",
                     "percent_identity", "query_coverage", "lowest_rank"]
                  + RANKS)


def by_reads_descending(row):
    """Sorting rule: most reads first; on a tie, alphabetical ASV ID."""
    return (-int(row["reads"]), row["asv_id"])


def link_rows(demo_birds, counts_by_marker, classifications_by_marker):
    """
    Join the three tables into one list of rows (see the top of this file).

    Input:  demo_birds                 rows of demo_birds.tsv
            counts_by_marker           {marker: rows of asv_counts.tsv}
            classifications_by_marker  {marker: rows of <marker>_classifications.tsv}
    Output: rows with the LINKED_COLUMNS, ordered by bird (as in demo_birds), then marker,
            then most reads first. Only classified ASVs are included.
    """
    linked = []
    for bird in demo_birds:
        for marker in MARKERS:
            if marker not in classifications_by_marker or marker not in counts_by_marker:
                continue

            classification_by_asv = {}
            for row in classifications_by_marker[marker]:
                classification_by_asv[row["asv_id"]] = row

            # All of this bird's reads for this marker (every ASV, not only the classified ones).
            bird_total = 0
            bird_rows = []
            for row in counts_by_marker[marker]:
                if row["sample_name"] == bird["sample_name"]:
                    bird_total = bird_total + int(row["reads"])
                    if row["asv_id"] in classification_by_asv:
                        bird_rows.append(row)
            bird_rows.sort(key=by_reads_descending)

            for count_row in bird_rows:
                classification = classification_by_asv[count_row["asv_id"]]
                linked_row = {}
                for column in BIRD_COLUMNS:
                    linked_row[column] = bird[column]
                linked_row["marker"] = marker
                linked_row["asv_id"] = count_row["asv_id"]
                linked_row["reads"] = count_row["reads"]
                linked_row["percent_of_bird_reads"] = round(100 * int(count_row["reads"]) / bird_total, 1)
                for column in ["best_ref_id", "percent_identity", "query_coverage", "lowest_rank"] + RANKS:
                    linked_row[column] = classification[column]
                linked.append(linked_row)
    return linked


def main():
    parser = argparse.ArgumentParser(description="Link the classified demo ASVs to their birds.")
    parser.add_argument("--smoke-test", action="store_true", help="use the smoke-test files")
    arguments = parser.parse_args()

    if arguments.smoke_test:
        data_folder = PROJECT_FOLDER / "data" / "smoke"
        checkpoint_folder = PROJECT_FOLDER / "results" / "smoke" / "checkpoint"
    else:
        data_folder = PROJECT_FOLDER / "data"
        checkpoint_folder = PROJECT_FOLDER / "results" / "checkpoint"

    demo_birds = read_tsv(data_folder / "demo" / "demo_birds.tsv")
    counts_by_marker = {}
    classifications_by_marker = {}
    for marker in MARKERS:
        classification_file = checkpoint_folder / (marker + "_classifications.tsv")
        counts_file = data_folder / "processed" / marker / "asv_counts.tsv"
        if classification_file.exists() and counts_file.exists():
            classifications_by_marker[marker] = read_tsv(classification_file)
            counts_by_marker[marker] = read_tsv(counts_file)
        else:
            print(marker + ": not classified yet, skipped")
    if len(classifications_by_marker) == 0:
        raise SystemExit("No classifications found in " + str(checkpoint_folder.relative_to(PROJECT_FOLDER))
                         + ". Run script 10 first.")

    linked = link_rows(demo_birds, counts_by_marker, classifications_by_marker)
    output_file = checkpoint_folder / "bird_asv_taxonomy.tsv"
    write_tsv(output_file, LINKED_COLUMNS, linked)
    print("Linked " + str(len(linked)) + " (bird, ASV) pairs for " + str(len(demo_birds)) + " birds -> "
          + str(output_file.relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
