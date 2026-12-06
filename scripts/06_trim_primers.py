# Step 06. Trim primers with Cutadapt
# Reads FASTQs from data/raw/fastq/<MARKER>/ and primers from config/primers.tsv.
# Writes trimmed FASTQs under data/work/<MARKER>/trimmed/.

import argparse
import subprocess
import sys
from pathlib import Path

from tools import read_tsv

PROJECT = Path(__file__).resolve().parent.parent
CUTADAPT = str(Path(sys.executable).parent / "cutadapt")  # installed next to this Python

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C", "R": "Y", "Y": "R", "K": "M", "M": "K",
              "B": "V", "V": "B", "D": "H", "H": "D", "S": "S", "W": "W", "N": "N"}


def reverse_complement(sequence):
    """The other DNA strand: reverse the letters and swap each for its partner."""
    result = ""
    for letter in reversed(sequence):
        result = result + COMPLEMENT[letter]
    return result


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    args = parser.parse_args()

    # 1. Look up the marker-specific primers.
    for row in read_tsv(PROJECT / "config" / "primers.tsv"):
        if row["marker"] == args.marker:
            forward = row["forward_primer"]
            reverse = row["reverse_primer"]

    raw_folder = PROJECT / "data" / "raw" / "fastq" / args.marker
    out_folder = PROJECT / "data" / "work" / args.marker / "trimmed"
    out_folder.mkdir(parents=True, exist_ok=True)

    # 2. Find each sample's FASTQ files.
    for r1 in sorted(raw_folder.glob("*_R1.fastq.gz")):
        r2 = raw_folder / r1.name.replace("_R1", "_R2")
        if not r2.exists():
            print("skipped (no R2 file; run step 5 again):", r1.name)
            continue
        # 3. Trim paired COI reads or forward-only ITS2 and 16S reads.
        if args.marker != "COI":
            # ITS2 and 16S: read 1 only (see docs/data_notes.md).
            # 16S must reach the 806R site, so every read is exactly the V4 region.
            end_rule = "optional"
            if args.marker == "16S":
                end_rule = "required"
            command = [
                CUTADAPT,
                "-a", "^" + forward + ";required..." + reverse_complement(reverse) + ";" + end_rule,
                "--discard-untrimmed", "--minimum-length", "50", "--cores", "0", "--report", "minimal",
                "-o", str(out_folder / r1.name), str(r1),
            ]
        else:
            command = [
                CUTADAPT,
                "-a", "^" + forward + ";required..." + reverse_complement(reverse) + ";optional",
                "-A", "^" + reverse + ";required..." + reverse_complement(forward) + ";optional",
                "--discard-untrimmed", "--pair-filter=any", "--minimum-length", "50",
                "--cores", "0", "--report", "minimal",
                "-o", str(out_folder / r1.name), "-p", str(out_folder / r2.name),
                str(r1), str(r2),
            ]
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        # The minimal report is a header line and a numbers line; columns 2 and 7 are pairs in / out.
        numbers = result.stdout.strip().split("\n")[1].split("\t")
        print(r1.name.replace("_R1.fastq.gz", "") + ": kept " + numbers[6] + " of " + numbers[1] + " read pairs")


if __name__ == "__main__":
    main()
