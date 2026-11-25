"""
05_download_reads.py — Download the raw sequencing reads (FASTQ files) for one marker.

WHAT THIS SCRIPT DOES
    Every bird sample was sequenced on an Illumina MiSeq machine, which reads each DNA
    fragment from both ends. So each sample has two FASTQ files:
        <sample>_R1.fastq.gz   the forward reads
        <sample>_R2.fastq.gz   the reverse reads
    This script downloads both files for every study bird (include_in_study = yes in
    data/processed/birds.tsv), for ONE marker at a time, from ENA.

    Each file is checked against the size and MD5 fingerprint that ENA publishes. Files
    that are already complete are skipped, so the script is safe to re-run after an
    interruption.

WHY ONE MARKER AT A TIME?
    All the reads together take ~12 GB (16S 4.9 GB, ITS2 4.6 GB, COI 2.5 GB). Doing one
    marker at a time keeps the disk from filling up. The script checks the free space
    before it starts.

WHY SEVERAL DOWNLOADS AT ONCE?
    ENA sends each file slowly (about 0.2 MB per second when this was written), but it
    allows many files at the same time, like opening more checkout lanes in a store.
    Eight downloads at once measured about 1.1 MB per second in total, so COI takes
    roughly 40 minutes and each of the bigger markers about 75 minutes.

HOW TO RUN IT (from the project folder)
    .venv/bin/python scripts/05_download_reads.py --marker COI
    .venv/bin/python scripts/05_download_reads.py --marker COI --parallel 12   # more lanes
    .venv/bin/python scripts/05_download_reads.py --marker COI --smoke-test
        The smoke test downloads only 2 samples: one ʻApapane (native) and one Warbling
        White-eye (introduced) from the same island, into data/smoke/raw/fastq/COI/.

OUTPUT
    data/raw/fastq/<MARKER>/<sample_name>_R1.fastq.gz and _R2.fastq.gz
    (Sample names come from NCBI and all end in "-16S", even for COI and ITS2 files.
    That is just how the samples were named; the marker is the folder name.)
"""

import argparse
import csv
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from download_tools import download_file, log_download

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
BIRDS_FILE = PROJECT_FOLDER / "data" / "processed" / "birds.tsv"
RUNS_FILE = PROJECT_FOLDER / "data" / "processed" / "runs.tsv"
DOWNLOAD_LOG_FILE = PROJECT_FOLDER / "data" / "raw" / "DOWNLOAD_LOG.txt"

# Keep this much disk space free on top of the files being downloaded.
SAFETY_MARGIN_BYTES = 2_000_000_000

# For the smoke test: a native and an introduced species, looked for on these islands in order.
SMOKE_TEST_SPECIES = ["APAP", "WAWE"]
SMOKE_TEST_ISLANDS = ["Kauai", "Maui", "Hawaii"]


def read_tsv(path):
    """Read a tab-separated table into a list of dictionaries (one per row)."""
    rows = []
    with open(path, encoding="utf-8", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def runs_for_study_birds(marker):
    """
    Return the runs (rows of runs.tsv) for this marker whose bird is in the study,
    each with the bird's row attached under the key "bird".
    """
    bird_by_name = {}
    for bird in read_tsv(BIRDS_FILE):
        bird_by_name[bird["sample_name"]] = bird

    chosen_runs = []
    for run in read_tsv(RUNS_FILE):
        if run["marker"] != marker:
            continue
        bird = bird_by_name[run["sample_name"]]
        if bird["include_in_study"] == "yes":
            run["bird"] = bird
            chosen_runs.append(run)
    return chosen_runs


def pick_smoke_test_runs(runs):
    """
    Pick 2 runs for the smoke test: the alphabetically first ʻApapane and the first
    Warbling White-eye on the first island (Kauai, then Maui, then Hawaii) that has both.
    Comparing a native and an introduced bird from the same island previews the project.
    """
    for island in SMOKE_TEST_ISLANDS:
        picked = []
        for species_code in SMOKE_TEST_SPECIES:
            for run in runs:
                if run["bird"]["island"] == island and run["bird"]["species_code"] == species_code:
                    picked.append(run)
                    break
        if len(picked) == len(SMOKE_TEST_SPECIES):
            return picked
    raise RuntimeError("No island has both an ʻApapane and a Warbling White-eye for this marker")


def bytes_still_to_download(runs, fastq_folder):
    """Add up the sizes of the files that are not on disk yet (used for the disk-space check)."""
    total = 0
    for run in runs:
        for read_number in ["1", "2"]:
            path = fastq_folder / (run["sample_name"] + "_R" + read_number + ".fastq.gz")
            if not path.exists():
                total = total + int(run["fastq_" + read_number + "_bytes"])
    return total


def make_download_jobs(runs, fastq_folder):
    """
    Make one "job" per file to download: 2 files (R1 and R2) per run.
    A job is a dictionary holding everything needed to download and check one file.
    """
    jobs = []
    for run in runs:
        for read_number in ["1", "2"]:
            jobs.append({
                "run": run,
                "read_number": read_number,
                "url": run["fastq_" + read_number + "_url"],
                "destination": fastq_folder / (run["sample_name"] + "_R" + read_number + ".fastq.gz"),
                "expected_bytes": int(run["fastq_" + read_number + "_bytes"]),
                "expected_md5": run["fastq_" + read_number + "_md5"],
            })
    return jobs


def do_download_job(job):
    """Download (or skip) one file. Returns the job with its outcome added. Runs in a helper thread."""
    job["outcome"] = download_file(job["url"], job["destination"],
                                   expected_bytes=job["expected_bytes"], expected_md5=job["expected_md5"])
    return job


def main():
    parser = argparse.ArgumentParser(description="Download the FASTQ files for one marker.")
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    parser.add_argument("--parallel", type=int, default=8, help="how many files to download at once (default 8)")
    parser.add_argument("--smoke-test", action="store_true", help="download only 2 samples")
    arguments = parser.parse_args()

    runs = runs_for_study_birds(arguments.marker)
    if arguments.smoke_test:
        runs = pick_smoke_test_runs(runs)
        fastq_folder = PROJECT_FOLDER / "data" / "smoke" / "raw" / "fastq" / arguments.marker
    else:
        fastq_folder = PROJECT_FOLDER / "data" / "raw" / "fastq" / arguments.marker
    fastq_folder.mkdir(parents=True, exist_ok=True)

    # Check the disk space before starting.
    needed = bytes_still_to_download(runs, fastq_folder)
    free = shutil.disk_usage(fastq_folder).free
    print(arguments.marker + ": " + str(len(runs)) + " samples, about "
          + str(round(needed / 1_000_000_000, 2)) + " GB to download, "
          + str(round(free / 1_000_000_000, 1)) + " GB free")
    if needed + SAFETY_MARGIN_BYTES > free:
        raise SystemExit("Not enough free disk space. Free up space and run this again.")

    # Hand the jobs to a pool of helper threads; pool.map gives the finished jobs back
    # in the original order. Printing and logging stay here, in the main thread, so
    # lines from different downloads never get mixed together.
    jobs = make_download_jobs(runs, fastq_folder)
    with ThreadPoolExecutor(max_workers=arguments.parallel) as pool:
        for number, job in enumerate(pool.map(do_download_job, jobs), start=1):
            run = job["run"]
            if job["outcome"] == "downloaded":
                log_download(DOWNLOAD_LOG_FILE, arguments.marker + " reads " + run["run_accession"],
                             job["url"], job["destination"].relative_to(PROJECT_FOLDER))
            print("[" + str(number) + "/" + str(len(jobs)) + " files] " + run["run_accession"] + " "
                  + run["sample_name"] + " (" + run["bird"]["species_code"] + ", " + run["bird"]["island"]
                  + ") R" + job["read_number"] + ": " + job["outcome"])

    print("")
    print("Done. FASTQ files are in " + str(fastq_folder.relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
