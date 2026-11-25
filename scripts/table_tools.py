"""
table_tools.py — Read and write the project's tables (.tsv) and sequence files (.fasta).

The numbered scripts all use these few functions, so every file is read and written
the same way: tab-separated, one header row, UTF-8 text (docs/contract.md, section 2).
"""

import csv


def read_tsv(path):
    """
    Read a tab-separated table into a list of dictionaries, one per row.
    Example row: {"sample_name": "1490-89708-16S", "island": "Hawaii", ...}
    """
    rows = []
    with open(path, encoding="utf-8", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def write_tsv(path, columns, rows):
    """Write a list of dictionaries as a tab-separated table, with the columns in the given order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_fasta(path):
    """
    Read a FASTA file into a list of (ID, sequence) pairs, in file order.
    The ID is the text after ">" up to the first space; sequences may span several lines.
    """
    records = []
    current_id = None
    current_pieces = []
    with open(path, encoding="utf-8") as fasta_file:
        for line in fasta_file:
            line = line.strip()
            if line.startswith(">"):
                if current_id is not None:
                    records.append((current_id, "".join(current_pieces)))
                current_id = line[1:].split()[0]
                current_pieces = []
            elif line != "":
                current_pieces.append(line)
    if current_id is not None:
        records.append((current_id, "".join(current_pieces)))
    return records


def write_fasta(path, records):
    """Write (ID, sequence) pairs as a FASTA file, one line per sequence."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fasta_file:
        for record_id, sequence in records:
            fasta_file.write(">" + record_id + "\n" + sequence + "\n")
