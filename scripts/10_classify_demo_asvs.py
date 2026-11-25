"""
10_classify_demo_asvs.py — Week 13 checkpoint: identify the demo ASVs with Smith-Waterman.

WHAT THIS SCRIPT DOES
    For each marker, it runs Codex's classifier (src/classify_asvs.py) on the demo ASVs
    chosen by script 09, against that marker's full reference library. It uses the
    scoring settings in config/scoring.tsv. The command-line flags are the ones fixed in
    docs/contract.md, section 5.

    The classifier saves each ASV's answer as soon as it is done and skips finished ASVs
    when restarted, so an interrupted run can simply be started again.

HOW TO RUN IT (from the project folder; needs Codex's tasks X5 and X6)
    .venv/bin/python scripts/10_classify_demo_asvs.py
    .venv/bin/python scripts/10_classify_demo_asvs.py --smoke-test
        The smoke test classifies the smoke-test demo ASVs against the 2,000-reference
        smoke libraries (data/reference/<MARKER>/smoke_reference.*), so it takes seconds.

OUTPUT
    results/checkpoint/<MARKER>_classifications.tsv    (format: docs/contract.md, section 2)
    With --smoke-test, "data/" becomes "data/smoke/" for the inputs and "results/" becomes
    "results/smoke/".
"""

import argparse
import subprocess
import sys
from pathlib import Path

from table_tools import read_tsv

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
CLASSIFIER = PROJECT_FOLDER / "src" / "classify_asvs.py"          # Codex, task X5
SCORING_FILE = PROJECT_FOLDER / "config" / "scoring.tsv"
MARKERS = ["COI", "ITS2", "16S"]


def read_scoring_settings():
    """Read config/scoring.tsv into {marker: row}."""
    settings = {}
    for row in read_tsv(SCORING_FILE):
        settings[row["marker"]] = row
    return settings


def build_classifier_command(asv_file, reference_fasta, reference_taxonomy, output_file, scoring):
    """The command for Codex's classifier, with exactly the flags in docs/contract.md."""
    return [sys.executable, str(CLASSIFIER),
            "--asvs", str(asv_file),
            "--reference-fasta", str(reference_fasta),
            "--reference-taxonomy", str(reference_taxonomy),
            "--output", str(output_file),
            "--match", scoring["match"],
            "--mismatch", scoring["mismatch"],
            "--gap", scoring["gap"],
            "--min-coverage", scoring["min_coverage"],
            "--fast"]


def main():
    parser = argparse.ArgumentParser(description="Classify the demo ASVs with Smith-Waterman.")
    parser.add_argument("--smoke-test", action="store_true", help="use the smoke-test ASVs and the 2,000-reference libraries")
    arguments = parser.parse_args()

    if not CLASSIFIER.exists():
        raise SystemExit("Waiting for Codex task X5: src/classify_asvs.py does not exist yet.")

    if arguments.smoke_test:
        demo_folder = PROJECT_FOLDER / "data" / "smoke" / "demo"
        output_folder = PROJECT_FOLDER / "results" / "smoke" / "checkpoint"
        library_name = "smoke_reference"
    else:
        demo_folder = PROJECT_FOLDER / "data" / "demo"
        output_folder = PROJECT_FOLDER / "results" / "checkpoint"
        library_name = "reference"
    output_folder.mkdir(parents=True, exist_ok=True)
    scoring_by_marker = read_scoring_settings()

    for marker in MARKERS:
        asv_file = demo_folder / (marker + "_demo_asvs.fasta")
        if not asv_file.exists():
            print(marker + ": no demo ASVs (" + str(asv_file.relative_to(PROJECT_FOLDER)) + " is missing), skipped")
            continue
        reference_folder = PROJECT_FOLDER / "data" / "reference" / marker
        scoring = scoring_by_marker[marker]
        print(marker + ": classifying with match " + scoring["match"] + ", mismatch " + scoring["mismatch"]
              + ", gap " + scoring["gap"] + " against " + library_name + ".fasta")
        command = build_classifier_command(asv_file,
                                           reference_folder / (library_name + ".fasta"),
                                           reference_folder / (library_name + "_taxonomy.tsv"),
                                           output_folder / (marker + "_classifications.tsv"),
                                           scoring)
        subprocess.run(command, check=True)
    print("")
    print("Done. Classifications are in " + str(output_folder.relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
