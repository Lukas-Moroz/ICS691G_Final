"""
06_trim_primers.py — Cut the PCR primers off the reads of one marker (using cutadapt).

WHY THIS IS NEEDED
    Each DNA fragment was copied by PCR between two primers (short known sequences, listed
    in config/primers.tsv). The primers are at the start of every read, but they come
    from the primer tube, not from the bird's food or bacteria, so they must be removed.

    The fragments (about 180-390 bases) are often SHORTER than the 300-base reads. Then
    the machine reads past the end of the fragment, into the other primer and beyond:

        read 1:  [forward primer][ the real DNA ][reverse primer, backwards][junk]
        read 2:  [reverse primer][ the real DNA, other strand ][forward primer, backwards][junk]

    So for each read we give cutadapt a "linked" pair of patterns:
      * the primer at the start, which is REQUIRED. A read pair without it is thrown
        away, because it is probably not our amplicon.
      * the other primer written backwards (its reverse complement) further along, which
        is OPTIONAL. If it is there, it and everything after it is cut off.
    We tested this on made-up reads: a read with both primers comes out as just the
    middle part, a read with only the start primer is kept with the start cut off, and
    a read without the start primer is removed.

HOW TO RUN IT (from the project folder)
    .venv/bin/python scripts/06_trim_primers.py --marker COI
    .venv/bin/python scripts/06_trim_primers.py --marker COI --smoke-test   # the 2 smoke-test samples

INPUT     data/raw/fastq/<MARKER>/<sample>_R1.fastq.gz and _R2.fastq.gz       (from script 05)
OUTPUT    data/work/<MARKER>/trimmed/<sample>_R1.fastq.gz and _R2.fastq.gz   (used by script 07)
          data/work/<MARKER>/cutadapt_reports/<sample>.json                 (cutadapt's own report)
          results/<MARKER>_primer_trimming.tsv     reads in / kept, per sample (look at this!)
    With --smoke-test, "data/" becomes "data/smoke/" and "results/" becomes "results/smoke/".
"""

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
PRIMERS_FILE = PROJECT_FOLDER / "config" / "primers.tsv"

# cutadapt is installed in the same environment as this Python, in the same "bin" folder.
CUTADAPT_PROGRAM = str(Path(sys.executable).parent / "cutadapt")

# After cutting, reads shorter than this are too short to be real amplicons.
MINIMUM_LENGTH = 50

# The partner letter for every DNA letter. The ambiguous IUPAC letters in the primers
# (for example W = A or T, Y = C or T) have partners too.
COMPLEMENT = {
    "A": "T", "T": "A", "C": "G", "G": "C",
    "R": "Y", "Y": "R", "K": "M", "M": "K", "B": "V", "V": "B", "D": "H", "H": "D",
    "S": "S", "W": "W", "N": "N",
}


def reverse_complement(sequence):
    """
    The other DNA strand read in its own direction: reverse the order, then swap each
    letter for its partner. Example: "AACG" -> reversed "GCAA" -> complement "CGTT".
    (Codex's src/fasta_tools.py has the same function for the aligner; this script keeps
    its own copy so the data side does not depend on the aligner code.)
    """
    result = ""
    for letter in reversed(sequence.upper()):
        if letter not in COMPLEMENT:
            raise ValueError("Unknown DNA letter: " + letter)
        result = result + COMPLEMENT[letter]
    return result


def read_primers(marker):
    """Return (forward primer, reverse primer) for a marker from config/primers.tsv."""
    with open(PRIMERS_FILE, encoding="utf-8", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        for row in reader:
            if row["marker"] == marker:
                return row["forward_primer"], row["reverse_primer"]
    raise ValueError("No primers listed for marker " + marker)


def build_cutadapt_command(forward_primer, reverse_primer, input_r1, input_r2, output_r1, output_r2, report):
    """
    Build the cutadapt command (a list of words) for one sample.

      -a "^FWD;required...RC(REV);optional"   read 1: forward primer required at the very
                                              start (^), reverse primer backwards optional
      -A "^REV;required...RC(FWD);optional"   read 2: the same idea from the other end
      --discard-untrimmed --pair-filter=any   drop the pair if EITHER read lacks its primer
    """
    read_1_pattern = "^" + forward_primer + ";required..." + reverse_complement(reverse_primer) + ";optional"
    read_2_pattern = "^" + reverse_primer + ";required..." + reverse_complement(forward_primer) + ";optional"
    return [
        CUTADAPT_PROGRAM,
        "-a", read_1_pattern,
        "-A", read_2_pattern,
        "--discard-untrimmed",
        "--pair-filter=any",
        "--minimum-length", str(MINIMUM_LENGTH),
        "--cores", "0",
        "--json", str(report),
        "--report", "minimal",
        "-o", str(output_r1),
        "-p", str(output_r2),
        str(input_r1),
        str(input_r2),
    ]


def read_pair_counts(report_file):
    """From cutadapt's JSON report, return (read pairs going in, read pairs kept)."""
    with open(report_file) as file:
        report = json.load(file)
    return report["read_counts"]["input"], report["read_counts"]["output"]


def list_samples(fastq_folder):
    """Find every sample that has both an _R1 and an _R2 file. Returns sorted sample names."""
    samples = []
    for r1_file in sorted(fastq_folder.glob("*_R1.fastq.gz")):
        sample_name = r1_file.name[:-len("_R1.fastq.gz")]
        r2_file = fastq_folder / (sample_name + "_R2.fastq.gz")
        if not r2_file.exists():
            raise FileNotFoundError("Missing the reverse-read file " + str(r2_file))
        samples.append(sample_name)
    return samples


def main():
    parser = argparse.ArgumentParser(description="Remove the PCR primers from the reads of one marker.")
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    parser.add_argument("--smoke-test", action="store_true", help="use the smoke-test samples from script 05")
    arguments = parser.parse_args()
    marker = arguments.marker

    if arguments.smoke_test:
        data_folder = PROJECT_FOLDER / "data" / "smoke"
        results_folder = PROJECT_FOLDER / "results" / "smoke"
    else:
        data_folder = PROJECT_FOLDER / "data"
        results_folder = PROJECT_FOLDER / "results"
    fastq_folder = data_folder / "raw" / "fastq" / marker
    trimmed_folder = data_folder / "work" / marker / "trimmed"
    report_folder = data_folder / "work" / marker / "cutadapt_reports"
    trimmed_folder.mkdir(parents=True, exist_ok=True)
    report_folder.mkdir(parents=True, exist_ok=True)
    results_folder.mkdir(parents=True, exist_ok=True)

    forward_primer, reverse_primer = read_primers(marker)
    samples = list_samples(fastq_folder)
    print(marker + ": trimming primers from " + str(len(samples)) + " samples")
    print("   forward primer " + forward_primer + ", reverse primer " + reverse_primer)

    summary_rows = []
    for number, sample in enumerate(samples, start=1):
        report_file = report_folder / (sample + ".json")
        command = build_cutadapt_command(
            forward_primer, reverse_primer,
            fastq_folder / (sample + "_R1.fastq.gz"), fastq_folder / (sample + "_R2.fastq.gz"),
            trimmed_folder / (sample + "_R1.fastq.gz"), trimmed_folder / (sample + "_R2.fastq.gz"),
            report_file)
        subprocess.run(command, check=True, capture_output=True, text=True)

        pairs_in, pairs_kept = read_pair_counts(report_file)
        percent_kept = round(100 * pairs_kept / pairs_in, 1) if pairs_in > 0 else 0.0
        summary_rows.append({"sample_name": sample, "read_pairs_in": pairs_in,
                             "read_pairs_kept": pairs_kept, "percent_kept": percent_kept})
        print("[" + str(number) + "/" + str(len(samples)) + "] " + sample + ": kept "
              + str(pairs_kept) + " of " + str(pairs_in) + " read pairs (" + str(percent_kept) + "%)")

    summary_file = results_folder / (marker + "_primer_trimming.tsv")
    with open(summary_file, "w", encoding="utf-8", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=["sample_name", "read_pairs_in", "read_pairs_kept", "percent_kept"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in summary_rows:
            writer.writerow(row)
    print("")
    print("Summary written to " + str(summary_file.relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
