"""
09_make_demo_set.py — Week 13 checkpoint: choose the demo birds and the ASVs to identify.

WHAT THIS SCRIPT DOES
    The checkpoint demo identifies real ASVs and links them to individual birds. Running
    Smith-Waterman on every ASV takes hours, so the demo uses a small, well-chosen set:

      * 6 birds: ʻApapane (native) and Warbling White-eye (introduced), each on Kauaʻi,
        Maui and Hawaiʻi Island. Natives and introduced birds on the SAME islands are a
        small preview of the project's question: does island or native status matter more?
      * For each species-and-island group, the study bird (include_in_study = yes) with
        the most reads across the markers. A bird must have reads for every marker that
        has ASVs. Ties go to the alphabetically first sample name.
      * For each chosen bird and marker, its 5 most common ASVs.

HOW TO RUN IT (from the project folder; needs scripts 02 and 07 to have run)
    .venv/bin/python scripts/09_make_demo_set.py
    .venv/bin/python scripts/09_make_demo_set.py --smoke-test   # uses the smoke-test ASVs,
                                                                # top 2 ASVs per bird

OUTPUT
    data/demo/demo_birds.tsv            the chosen birds and their read totals
    data/demo/<MARKER>_demo_asvs.fasta  the ASVs to classify (each ASV listed once)
    With --smoke-test, "data/" becomes "data/smoke/" for the ASV inputs and the outputs.
"""

import argparse
from pathlib import Path

from table_tools import read_fasta, read_tsv, write_fasta, write_tsv

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
BIRDS_FILE = PROJECT_FOLDER / "data" / "processed" / "birds.tsv"

MARKERS = ["COI", "ITS2", "16S"]
DEMO_SPECIES = ["APAP", "WAWE"]              # ʻApapane (native), Warbling White-eye (introduced)
DEMO_ISLANDS = ["Kauai", "Maui", "Hawaii"]
DEMO_BIRD_COLUMNS = ["sample_name", "species_code", "species_common", "island", "foraging_guild",
                     "native_status", "COI_reads", "ITS2_reads", "16S_reads"]


def total_reads_per_sample(count_rows):
    """Add up the reads of every ASV in each sample: {sample_name: total reads}."""
    totals = {}
    for row in count_rows:
        totals[row["sample_name"]] = totals.get(row["sample_name"], 0) + int(row["reads"])
    return totals


def choose_demo_birds(birds, totals_by_marker):
    """
    Pick one bird per (species, island) group, following the rules at the top of this file.

    Input:  birds             rows of birds.tsv
            totals_by_marker  {"COI": {sample_name: total reads}, ...} for the markers with ASVs
    Output: the chosen birds (rows of birds.tsv), in the order of DEMO_SPECIES and DEMO_ISLANDS
    """
    chosen = []
    for species_code in DEMO_SPECIES:
        for island in DEMO_ISLANDS:
            best_bird = None
            best_total = -1
            for bird in birds:
                if bird["include_in_study"] != "yes":
                    continue
                if bird["species_code"] != species_code or bird["island"] != island:
                    continue
                total = 0
                has_every_marker = True
                for marker in totals_by_marker:
                    if bird["sample_name"] not in totals_by_marker[marker]:
                        has_every_marker = False
                    else:
                        total = total + totals_by_marker[marker][bird["sample_name"]]
                if not has_every_marker:
                    continue
                # Strictly greater keeps the alphabetically first bird when totals tie
                # (birds.tsv is sorted by sample name).
                if total > best_total:
                    best_bird = bird
                    best_total = total
            if best_bird is None:
                print("   no bird found for " + species_code + " on " + island + " (group skipped)")
            else:
                chosen.append(best_bird)
    return chosen


def by_reads_descending(row):
    """Sorting rule: most reads first; on a tie, alphabetical ASV ID (so the result never changes)."""
    return (-int(row["reads"]), row["asv_id"])


def top_asvs_for_bird(count_rows, sample_name, how_many):
    """Return the IDs of a bird's `how_many` most common ASVs, most common first."""
    rows_for_bird = []
    for row in count_rows:
        if row["sample_name"] == sample_name:
            rows_for_bird.append(row)
    rows_for_bird.sort(key=by_reads_descending)
    top_ids = []
    for row in rows_for_bird[:how_many]:
        top_ids.append(row["asv_id"])
    return top_ids


def main():
    parser = argparse.ArgumentParser(description="Choose the checkpoint demo birds and their ASVs.")
    parser.add_argument("--smoke-test", action="store_true", help="use the smoke-test ASVs; top 2 ASVs per bird")
    parser.add_argument("--asvs-per-bird", type=int, default=5)
    arguments = parser.parse_args()

    if arguments.smoke_test:
        data_folder = PROJECT_FOLDER / "data" / "smoke"
        asvs_per_bird = 2
    else:
        data_folder = PROJECT_FOLDER / "data"
        asvs_per_bird = arguments.asvs_per_bird
    demo_folder = data_folder / "demo"

    # Load the ASV tables of every marker that has been processed by script 07.
    counts_by_marker = {}
    totals_by_marker = {}
    for marker in MARKERS:
        counts_file = data_folder / "processed" / marker / "asv_counts.tsv"
        if counts_file.exists():
            counts_by_marker[marker] = read_tsv(counts_file)
            totals_by_marker[marker] = total_reads_per_sample(counts_by_marker[marker])
        else:
            print("   " + marker + ": no ASVs yet (" + str(counts_file.relative_to(PROJECT_FOLDER)) + " is missing)")
    if len(counts_by_marker) == 0:
        raise SystemExit("No ASV tables found. Run scripts 05-07 first.")

    print("Choosing demo birds...")
    chosen_birds = choose_demo_birds(read_tsv(BIRDS_FILE), totals_by_marker)

    demo_rows = []
    for bird in chosen_birds:
        row = {}
        for column in DEMO_BIRD_COLUMNS:
            if column.endswith("_reads"):
                marker = column[:-len("_reads")]
                row[column] = totals_by_marker.get(marker, {}).get(bird["sample_name"], "")
            else:
                row[column] = bird[column]
        demo_rows.append(row)
        print("   " + bird["species_code"] + " on " + bird["island"] + ": " + bird["sample_name"])
    write_tsv(demo_folder / "demo_birds.tsv", DEMO_BIRD_COLUMNS, demo_rows)

    for marker in counts_by_marker:
        chosen_ids = []
        for bird in chosen_birds:
            for asv_id in top_asvs_for_bird(counts_by_marker[marker], bird["sample_name"], asvs_per_bird):
                if asv_id not in chosen_ids:
                    chosen_ids.append(asv_id)
        all_sequences = dict(read_fasta(data_folder / "processed" / marker / "asv_sequences.fasta"))
        records = []
        for asv_id in chosen_ids:
            records.append((asv_id, all_sequences[asv_id]))
        write_fasta(demo_folder / (marker + "_demo_asvs.fasta"), records)
        print(marker + ": " + str(len(records)) + " ASVs to classify -> "
              + str((demo_folder / (marker + "_demo_asvs.fasta")).relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
