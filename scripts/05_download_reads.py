# Step 05. Download paired sequencing reads
# Uses birds.tsv and runs.tsv. The --subset flag selects checkpoint birds.
# Writes paired FASTQ files under data/raw/fastq/<MARKER>/.

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from tools import download_file, read_tsv

PROJECT = Path(__file__).resolve().parent.parent

# The checkpoint selects up to five birds per species on Hawaiʻi and Maui.
SUBSET_SPECIES = ["APAP", "IIWI", "HAAM", "WAWE"]
SUBSET_ISLANDS = ["Hawaii", "Maui"]
SUBSET_BIRDS_PER_GROUP = 5


def choose_birds(birds, use_subset):
    """Return the study birds, or only the checkpoint subset."""
    chosen = []
    count_per_group = {}
    for bird in birds:
        if bird["include_in_study"] != "yes":
            continue
        if use_subset:
            if bird["species_code"] not in SUBSET_SPECIES or bird["island"] not in SUBSET_ISLANDS:
                continue
            group = bird["species_code"] + " " + bird["island"]
            count_per_group[group] = count_per_group.get(group, 0) + 1
            if count_per_group[group] > SUBSET_BIRDS_PER_GROUP:
                continue
        chosen.append(bird["sample_name"])
    return chosen


def download_one(job):
    url, destination, md5 = job
    try:
        return destination.name + ": " + download_file(url, destination, md5)
    except RuntimeError:
        return destination.name + ": FAILED (run this script again later)"


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    parser.add_argument("--subset", action="store_true")
    args = parser.parse_args()

    # 1. Select the study cohort.
    birds = read_tsv(PROJECT / "data" / "processed" / "birds.tsv")
    chosen = choose_birds(birds, args.subset)
    folder = PROJECT / "data" / "raw" / "fastq" / args.marker

    # 2. Match the selected runs to both FASTQ files.
    jobs = []
    for run in read_tsv(PROJECT / "data" / "processed" / "runs.tsv"):
        if run["marker"] == args.marker and run["sample_name"] in chosen:
            for read in ["1", "2"]:
                destination = folder / (run["sample_name"] + "_R" + read + ".fastq.gz")
                jobs.append((run["fastq_" + read + "_url"], destination, run["fastq_" + read + "_md5"]))
    print(args.marker + ": " + str(len(jobs)) + " files")

    # 3. Download or verify the files.
    with ThreadPoolExecutor(max_workers=8) as pool:
        for message in pool.map(download_one, jobs):
            print(message)


if __name__ == "__main__":
    main()
