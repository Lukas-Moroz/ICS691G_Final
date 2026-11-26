# These helpers read and write the FASTA files used by the classifier.
# They also prepare DNA letters for alignment and reverse-strand searches.

COMPLEMENT = {
    "A": "T", "T": "A", "C": "G", "G": "C",
    "R": "Y", "Y": "R", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D",
    "N": "N", "S": "S", "W": "W",
}


def clean_sequence(seq):
    """Remove whitespace, uppercase the letters, and turn RNA U into DNA T."""
    return "".join(seq.split()).upper().replace("U", "T")


def finish_record(records, record_id, pieces, header_line):
    """Append one complete record or report the line of its empty header."""
    if not pieces:
        raise ValueError(f"Line {header_line}: empty FASTA record {record_id!r}")
    records.append((record_id, "".join(pieces)))


def read_fasta(path):
    """Read ordered (ID, sequence) pairs from a FASTA file at path."""
    records = []
    seen_ids = set()
    record_id = None
    pieces = []

    with open(path, encoding="utf-8") as fasta_file:
        for line_number, line in enumerate(fasta_file, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if record_id is not None:
                    finish_record(records, record_id, pieces, header_line)
                fields = line[1:].split(maxsplit=1)
                if not fields:
                    raise ValueError(f"Line {line_number}: missing FASTA ID")
                record_id = fields[0]
                if record_id in seen_ids:
                    raise ValueError(f"Line {line_number}: duplicate FASTA ID {record_id!r}")
                seen_ids.add(record_id)
                header_line = line_number
                pieces = []
            else:
                if record_id is None:
                    raise ValueError(f"Line {line_number}: sequence before FASTA header")
                pieces.append(clean_sequence(line))

    if record_id is not None:
        finish_record(records, record_id, pieces, header_line)
    return records


def write_fasta(records, path, line_width=80):
    """Write ordered (ID, sequence) pairs to path, wrapping at line_width."""
    if line_width < 1:
        raise ValueError("FASTA line width must be positive")
    with open(path, "w", encoding="utf-8", newline="\n") as fasta_file:
        for record_id, sequence in records:
            fasta_file.write(f">{record_id}\n")
            for start in range(0, len(sequence), line_width):
                fasta_file.write(sequence[start:start + line_width] + "\n")


def reverse_complement(seq):
    """Return the complementary DNA strand in reverse order, including IUPAC letters."""
    letters = []
    for letter in reversed(clean_sequence(seq)):
        if letter not in COMPLEMENT:
            raise ValueError(f"Unknown DNA letter {letter!r}")
        letters.append(COMPLEMENT[letter])
    return "".join(letters)
