"""
04_prepare_references.py — Turn the three downloaded reference libraries into one simple format.

WHAT THIS SCRIPT DOES
    The three libraries come in three different styles. This script rewrites each one
    in the format fixed in docs/contract.md, so the classifier can treat all three the
    same way:
        data/reference/<MARKER>/reference.fasta            the sequences, one line each
        data/reference/<MARKER>/reference_taxonomy.tsv     ref_id + 7 rank columns
        data/reference/<MARKER>/smoke_reference.fasta      2,000 random references,
        data/reference/<MARKER>/smoke_reference_taxonomy.tsv   for quick test runs
    and writes results/reference_summary.txt (how many references, their lengths,
    and how many are named down to genus and species).

WHERE EACH LIBRARY COMES FROM (downloaded by 03_download_references.py)
    16S   SILVA 138, cut to the V4 region            .qza files (a .qza is just a zip file)
    COI   BOLD, cut to the ANML primer region        .qza files
    ITS2  DB4Q2 "3_Derep" set (all plant ITS2 records, duplicates removed), inside a zip.
          We use the full-length set: the "restricted" set was cut with a different
          reverse primer (ITS4) and keeps only 17% of the references.

HOW THE NAMES ARE CLEANED (the same rules for every library)
    1. Remove the rank labels: "k__", "d__", "p__", ... and BOLD's "tax=".
    2. Underscores become spaces: "Escherichia_coli" -> "Escherichia coli".
    3. A name that is not really a name becomes blank. That is any name containing one
       of these WHOLE words: uncultured, unidentified, metagenome, unknown, unclassified,
       environmental, incertae, bacterium, archaeon. (Whole words matter: the real genus
       "Corynebacterium" must not be blanked just because it contains "bacterium".)
    4. A species written as "sp." ("Bradysia sp.") means "some species of Bradysia", so
       the species becomes blank.
    5. A species that is only one word ("multiceps", as DB4Q2 writes it) gets its genus
       put in front: "Mammillaria multiceps".
    6. Sequences: uppercase, U -> T, and gap symbols ("-" or ".") removed.
    7. A reference with no phylum name is dropped; it could not tell us anything.

HOW TO RUN IT (from the project folder)
    .venv/bin/python scripts/04_prepare_references.py               # all three markers (~1-2 min)
    .venv/bin/python scripts/04_prepare_references.py --marker COI  # just one marker
    .venv/bin/python scripts/04_prepare_references.py --smoke-test  # first 1,000 references
                                                                    # of each, into data/smoke/
"""

import argparse
import io
import random
import statistics
import zipfile
from pathlib import Path

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
RAW_REFERENCE_FOLDER = PROJECT_FOLDER / "data" / "raw" / "references"
SUMMARY_FILE = PROJECT_FOLDER / "results" / "reference_summary.txt"

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
TAXONOMY_COLUMNS = ["ref_id"] + RANKS
SMOKE_TEST_RECORDS = 1000
SMOKE_REFERENCE_SIZE = 2000
RANDOM_SEED = 1

UNINFORMATIVE_WORDS = ["uncultured", "unidentified", "metagenome", "unknown", "unclassified",
                       "environmental", "incertae", "bacterium", "archaeon"]

# Where each marker's sequences and taxonomy are. "*_inside" is the END of the file's
# path inside the zip (qza files put everything under a random-looking folder name).
SOURCES = {
    "16S": {
        "sequences_zip": RAW_REFERENCE_FOLDER / "16S" / "silva-138-99-seqs-515-806.qza",
        "sequences_inside": "/data/dna-sequences.fasta",
        "taxonomy_zip": RAW_REFERENCE_FOLDER / "16S" / "silva-138-99-tax-515-806.qza",
        "taxonomy_inside": "/data/taxonomy.tsv",
        "taxonomy_has_header": True,
    },
    "COI": {
        "sequences_zip": RAW_REFERENCE_FOLDER / "COI" / "bold_anml_seqs.qza",
        "sequences_inside": "/data/dna-sequences.fasta",
        "taxonomy_zip": RAW_REFERENCE_FOLDER / "COI" / "bold_anml_taxa.qza",
        "taxonomy_inside": "/data/taxonomy.tsv",
        "taxonomy_has_header": True,
    },
    "ITS2": {
        "sequences_zip": RAW_REFERENCE_FOLDER / "ITS2" / "QIIME2_RefDB_development_v3.zip",
        "sequences_inside": "3_Derep/NCBI_ITS2_Viridiplantae_fasta_file_2021_08_09.fasta",
        "taxonomy_zip": RAW_REFERENCE_FOLDER / "ITS2" / "QIIME2_RefDB_development_v3.zip",
        "taxonomy_inside": "3_Derep/NCBI_ITS2_Viridiplantae_taxonomic_lineages_2021_08_09.tsv",
        "taxonomy_has_header": False,
    },
}


# ==================================================================================
# Cleaning names and sequences
# ==================================================================================
def strip_rank_label(level_text):
    """Remove spaces, BOLD's "tax=" and labels like "g__": "g__Blautia" -> "Blautia"."""
    text = level_text.strip()
    if text.startswith("tax="):
        text = text[len("tax="):]
    if len(text) >= 3 and text[1:3] == "__":
        text = text[3:]
    return text


def is_uninformative(name):
    """True if the name contains a whole word like "uncultured" (see UNINFORMATIVE_WORDS)."""
    for word in name.split(" "):
        if word.lower() in UNINFORMATIVE_WORDS:
            return True
    return False


def clean_name(raw_level_text):
    """Clean one rank's name with rules 1-3 from the top of this file. Returns "" for a non-name."""
    name = strip_rank_label(raw_level_text)
    name = name.replace("_", " ").strip()
    if is_uninformative(name):
        return ""
    return name


def clean_species(species, genus):
    """
    Rules 4 and 5 for the species column:
      "Bradysia sp." -> ""            ("sp." means "some species", not a species name)
      "multiceps" + genus "Mammillaria" -> "Mammillaria multiceps"
    """
    words = species.split(" ")
    last_word = words[-1]
    if last_word == "sp." or last_word == "sp":
        return ""
    if len(words) == 1 and species != "" and genus != "":
        return genus + " " + species
    return species


def parse_taxonomy_text(taxonomy_text):
    """
    Turn one library's taxonomy text into our 7 clean names.
    Example: "d__Bacteria; p__Firmicutes; ...; g__Blautia; s__uncultured_bacterium"
          -> ["Bacteria", "Firmicutes", ..., "Blautia", ""]
    """
    levels = taxonomy_text.split(";")
    names = []
    for position in range(7):
        if position < len(levels):
            names.append(clean_name(levels[position]))
        else:
            names.append("")
    names[6] = clean_species(names[6], names[5])
    return names


def clean_sequence(sequence):
    """Uppercase, U -> T, and remove gap symbols ("-" and ".")."""
    sequence = sequence.strip().upper().replace("U", "T")
    sequence = sequence.replace("-", "").replace(".", "")
    return sequence


# ==================================================================================
# Reading the downloaded files
# ==================================================================================
def open_file_inside_zip(zip_path, name_ending):
    """Open the one file inside a zip whose path ends with name_ending, as text."""
    archive = zipfile.ZipFile(zip_path)
    for name in archive.namelist():
        if name.endswith(name_ending):
            return io.TextIOWrapper(archive.open(name), encoding="utf-8")
    raise FileNotFoundError("No file ending in " + name_ending + " inside " + str(zip_path))


def read_taxonomy(text_stream, has_header):
    """
    Read a two-column taxonomy table (ID, taxonomy text) into a dictionary:
        {"AM157415.1": ["Viridiplantae", "Streptophyta", ..., "Mammillaria multiceps"], ...}
    """
    taxonomy_by_id = {}
    if has_header:
        text_stream.readline()
    for line in text_stream:
        line = line.rstrip("\n")
        if line == "":
            continue
        columns = line.split("\t")
        taxonomy_by_id[columns[0].strip()] = parse_taxonomy_text(columns[1])
    return taxonomy_by_id


def read_fasta(text_stream, limit=None):
    """
    Read FASTA records: a ">ID" line, then one or more sequence lines.
    Output: a list of (ID, cleaned sequence). With a limit, stop after that many records.

    (Codex's src/fasta_tools.py does the same job for the aligner. This script keeps its
    own short copy so the data side does not depend on the aligner code.)
    """
    records = []
    current_id = None
    current_pieces = []
    for line in text_stream:
        line = line.strip()
        if line.startswith(">"):
            if current_id is not None:
                records.append((current_id, clean_sequence("".join(current_pieces))))
                if limit is not None and len(records) >= limit:
                    return records
            current_id = line[1:].split()[0]
            current_pieces = []
        elif line != "":
            current_pieces.append(line)
    if current_id is not None:
        records.append((current_id, clean_sequence("".join(current_pieces))))
    return records


# ==================================================================================
# Writing our format, and checking it
# ==================================================================================
def write_reference_files(references, taxonomy_by_id, fasta_path, taxonomy_path):
    """Write the FASTA (one line per sequence) and the matching taxonomy table."""
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    with open(fasta_path, "w", encoding="utf-8") as fasta_file:
        for ref_id, sequence in references:
            fasta_file.write(">" + ref_id + "\n" + sequence + "\n")
    with open(taxonomy_path, "w", encoding="utf-8") as taxonomy_file:
        taxonomy_file.write("\t".join(TAXONOMY_COLUMNS) + "\n")
        for ref_id, sequence in references:
            taxonomy_file.write(ref_id + "\t" + "\t".join(taxonomy_by_id[ref_id]) + "\n")


def check_against_contract(fasta_path, taxonomy_path):
    """
    Read the two files back and check the rules in docs/contract.md:
      * the taxonomy header is exactly ref_id + the 7 ranks
      * every FASTA ID is unique and has exactly one taxonomy row
      * no name still has a rank label like "g__"
    Stops with an error if anything is wrong; otherwise returns the number of references.
    """
    with open(taxonomy_path, encoding="utf-8") as taxonomy_file:
        header = taxonomy_file.readline().rstrip("\n").split("\t")
        if header != TAXONOMY_COLUMNS:
            raise ValueError("Wrong taxonomy header in " + str(taxonomy_path) + ": " + str(header))
        taxonomy_ids = []
        for line in taxonomy_file:
            columns = line.rstrip("\n").split("\t")
            if len(columns) != 8:
                raise ValueError("A taxonomy row does not have 8 columns: " + line)
            for name in columns[1:]:
                if "__" in name:
                    raise ValueError("A rank label was not removed: " + line)
            taxonomy_ids.append(columns[0])

    with open(fasta_path, encoding="utf-8") as fasta_file:
        fasta_ids = []
        for line in fasta_file:
            if line.startswith(">"):
                fasta_ids.append(line[1:].strip())

    if len(set(fasta_ids)) != len(fasta_ids):
        raise ValueError("Repeated IDs in " + str(fasta_path))
    if fasta_ids != taxonomy_ids:
        raise ValueError("The FASTA and taxonomy files do not list the same IDs in the same order")
    return len(fasta_ids)


# ==================================================================================
# One marker from start to finish
# ==================================================================================
def convert_marker(marker, source, output_folder, limit=None):
    """
    Convert one library to our format and write it to output_folder.

    Input:  marker name, its entry from SOURCES, the output folder, and an optional
            limit on how many sequences to read (used by --smoke-test)
    Output: (kept_references, statistics) where kept_references is a list of (ID, sequence)
    """
    print(marker + ": reading taxonomy...")
    taxonomy_by_id = read_taxonomy(open_file_inside_zip(source["taxonomy_zip"], source["taxonomy_inside"]),
                                   source["taxonomy_has_header"])
    print(marker + ": reading sequences...")
    all_references = read_fasta(open_file_inside_zip(source["sequences_zip"], source["sequences_inside"]), limit)

    kept = []
    counts = {"read": len(all_references), "no_taxonomy_row": 0, "no_phylum": 0, "empty_sequence": 0}
    for ref_id, sequence in all_references:
        if ref_id not in taxonomy_by_id:
            counts["no_taxonomy_row"] = counts["no_taxonomy_row"] + 1
        elif taxonomy_by_id[ref_id][1] == "":
            counts["no_phylum"] = counts["no_phylum"] + 1
        elif sequence == "":
            counts["empty_sequence"] = counts["empty_sequence"] + 1
        else:
            kept.append((ref_id, sequence))

    fasta_path = output_folder / marker / "reference.fasta"
    taxonomy_path = output_folder / marker / "reference_taxonomy.tsv"
    write_reference_files(kept, taxonomy_by_id, fasta_path, taxonomy_path)
    check_against_contract(fasta_path, taxonomy_path)
    counts["kept"] = len(kept)
    print(marker + ": kept " + str(len(kept)) + " of " + str(len(all_references)) + " references")

    write_smoke_reference(kept, taxonomy_by_id, output_folder / marker)
    return kept, describe_references(marker, kept, taxonomy_by_id, counts)


def write_smoke_reference(kept, taxonomy_by_id, marker_folder):
    """
    Write a random sample of 2,000 references (always the same sample, because the random
    seed is fixed). Quick test runs of the classifier use it instead of the full library.
    """
    sample_size = min(SMOKE_REFERENCE_SIZE, len(kept))
    chosen_positions = random.Random(RANDOM_SEED).sample(range(len(kept)), sample_size)
    chosen_positions.sort()
    sample = []
    for position in chosen_positions:
        sample.append(kept[position])
    fasta_path = marker_folder / "smoke_reference.fasta"
    taxonomy_path = marker_folder / "smoke_reference_taxonomy.tsv"
    write_reference_files(sample, taxonomy_by_id, fasta_path, taxonomy_path)
    check_against_contract(fasta_path, taxonomy_path)


def has_other_letters(sequence):
    """True if the sequence contains any letter other than A, C, G or T (for example N or R)."""
    for letter in sequence:
        if letter not in "ACGT":
            return True
    return False


def describe_references(marker, kept, taxonomy_by_id, counts):
    """Make the summary lines for one marker: counts, lengths, and naming depth."""
    lengths = []
    with_genus = 0
    with_species = 0
    with_other_letters = 0
    for ref_id, sequence in kept:
        lengths.append(len(sequence))
        if taxonomy_by_id[ref_id][5] != "":
            with_genus = with_genus + 1
        if taxonomy_by_id[ref_id][6] != "":
            with_species = with_species + 1
        if has_other_letters(sequence):
            with_other_letters = with_other_letters + 1
    total = len(kept)
    lines = [
        marker,
        "   references read:  " + str(counts["read"]),
        "   dropped: " + str(counts["no_taxonomy_row"]) + " with no taxonomy row, "
        + str(counts["no_phylum"]) + " with no phylum, " + str(counts["empty_sequence"]) + " empty",
        "   references kept:  " + str(total),
        "   length (bp): shortest " + str(min(lengths)) + ", median " + str(statistics.median(lengths))
        + ", longest " + str(max(lengths)),
        "   named to genus:   " + str(with_genus) + " (" + str(round(100 * with_genus / total, 1)) + "%)",
        "   named to species: " + str(with_species) + " (" + str(round(100 * with_species / total, 1)) + "%)",
        "   containing letters other than A/C/G/T (e.g. N): " + str(with_other_letters),
    ]
    return lines


def main():
    parser = argparse.ArgumentParser(description="Convert the reference libraries to the contract format.")
    parser.add_argument("--marker", choices=["COI", "ITS2", "16S"], help="only this marker (default: all three)")
    parser.add_argument("--smoke-test", action="store_true",
                        help="only the first 1,000 references of each library, written to data/smoke/reference/")
    arguments = parser.parse_args()

    if arguments.marker is None:
        markers = ["COI", "ITS2", "16S"]
    else:
        markers = [arguments.marker]

    if arguments.smoke_test:
        output_folder = PROJECT_FOLDER / "data" / "smoke" / "reference"
        limit = SMOKE_TEST_RECORDS
    else:
        output_folder = PROJECT_FOLDER / "data" / "reference"
        limit = None

    summary_lines = ["Reference libraries (written by scripts/04_prepare_references.py)", ""]
    for marker in markers:
        kept, lines = convert_marker(marker, SOURCES[marker], output_folder, limit)
        summary_lines.extend(lines)
        summary_lines.append("")

    print("")
    print("\n".join(summary_lines))
    if not arguments.smoke_test and arguments.marker is None:
        SUMMARY_FILE.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY_FILE.write_text("\n".join(summary_lines), encoding="utf-8")
        print("Summary written to " + str(SUMMARY_FILE.relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
