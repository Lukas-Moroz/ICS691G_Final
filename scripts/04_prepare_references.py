# Step 04. Prepare the reference libraries
# Reads marker archives from data/raw/references/.
# Writes reference.fasta and reference_taxonomy.tsv under data/reference/<MARKER>/.

import io
import sys
import zipfile
from pathlib import Path

from classifier import RANKS

PROJECT = Path(__file__).resolve().parent.parent
RAW = PROJECT / "data" / "raw" / "references"
COLUMN_OF_LABEL = {"k": 0, "d": 0, "p": 1, "c": 2, "o": 3, "f": 4, "g": 5, "s": 6}
NOT_NAMES = ["uncultured", "unidentified", "metagenome", "unknown", "unclassified",
             "environmental", "incertae", "bacterium", "archaeon"]

# (zip file, file inside it ending with..., taxonomy file inside ending with..., taxonomy has header?)
SOURCES = {
    "COI": (RAW / "COI" / "bold_anml_seqs.qza", "/data/dna-sequences.fasta",
            RAW / "COI" / "bold_anml_taxa.qza", "/data/taxonomy.tsv", True),
    "16S": (RAW / "16S" / "silva-138-99-seqs-515-806.qza", "/data/dna-sequences.fasta",
            RAW / "16S" / "silva-138-99-tax-515-806.qza", "/data/taxonomy.tsv", True),
    "ITS2": (RAW / "ITS2" / "QIIME2_RefDB_development_v3.zip",
             "3_Derep/NCBI_ITS2_Viridiplantae_fasta_file_2021_08_09.fasta",
             RAW / "ITS2" / "QIIME2_RefDB_development_v3.zip",
             "3_Derep/NCBI_ITS2_Viridiplantae_taxonomic_lineages_2021_08_09.tsv", False),
}


def open_in_zip(zip_path, name_ending):
    """Open the file inside a zip whose name ends with name_ending (a .qza is a zip)."""
    archive = zipfile.ZipFile(zip_path)
    for name in archive.namelist():
        if name.endswith(name_ending):
            return io.TextIOWrapper(archive.open(name), encoding="utf-8")
    raise FileNotFoundError(name_ending + " not found in " + str(zip_path))


# Taxonomy cleanup
def clean_name(name):
    """Underscores to spaces; blank if it is not a real name."""
    name = name.replace("_", " ").strip()
    for word in name.split(" "):
        if word.lower() in NOT_NAMES:
            return ""
    return name


def parse_taxonomy(text):
    """'k__Animalia; p__Arthropoda; ...' -> a list of 7 clean names."""
    names = [""] * 7
    levels = text.replace("tax=", "").split(";")
    for position in range(len(levels)):
        level = levels[position].strip()
        if len(level) >= 3 and level[1:3] == "__" and level[0] in COLUMN_OF_LABEL:
            column = COLUMN_OF_LABEL[level[0]]  # use the label
            level = level[3:]
        else:
            column = position  # no label: use the position
        if column < 7:
            names[column] = clean_name(level)

    species_words = names[6].split(" ")
    if species_words[-1] in ["sp.", "sp"]:
        names[6] = ""
    elif len(species_words) == 1 and names[6] != "" and names[5] != "":
        names[6] = names[5] + " " + names[6]
    return names


def convert(marker):
    sequence_zip, sequence_file, taxonomy_zip, taxonomy_file, has_header = SOURCES[marker]

    # 1. Read taxonomy by reference ID and place names in their labeled ranks.
    names_by_id = {}
    stream = open_in_zip(taxonomy_zip, taxonomy_file)
    if has_header:
        stream.readline()
    for line in stream:
        columns = line.rstrip("\n").split("\t")
        if len(columns) >= 2:
            names_by_id[columns[0].strip()] = parse_taxonomy(columns[1])

    # 2. Create the files for one marker.
    folder = PROJECT / "data" / "reference" / marker
    folder.mkdir(parents=True, exist_ok=True)
    fasta = open(folder / "reference.fasta", "w", encoding="utf-8")
    table = open(folder / "reference_taxonomy.tsv", "w", encoding="utf-8")
    table.write("ref_id\t" + "\t".join(RANKS) + "\n")

    # 3. Read each sequence and write it with its cleaned taxonomy.
    kept = 0
    total = 0
    current_id = None
    pieces = []
    for line in open_in_zip(sequence_zip, sequence_file):
        line = line.strip()
        if line.startswith(">"):
            kept = kept + write_one(fasta, table, current_id, pieces, names_by_id)
            total = total + 1
            current_id = line[1:].split()[0]
            pieces = []
        elif line != "":
            pieces.append(line)
    kept = kept + write_one(fasta, table, current_id, pieces, names_by_id)
    fasta.close()
    table.close()
    print(marker + ": kept " + str(kept) + " of " + str(total) + " references")


def write_one(fasta, table, ref_id, pieces, names_by_id):
    """Write one reference if it has a phylum. Returns 1 if written, else 0."""
    if ref_id is None or ref_id not in names_by_id or names_by_id[ref_id][1] == "":
        return 0
    sequence = "".join(pieces).upper().replace("U", "T").replace("-", "").replace(".", "")
    if sequence == "":
        return 0
    fasta.write(">" + ref_id + "\n" + sequence + "\n")
    table.write(ref_id + "\t" + "\t".join(names_by_id[ref_id]) + "\n")
    return 1


# Workflow
def main():
    markers = sys.argv[1:]  # e.g. "python scripts/04_prepare_references.py 16S"; none = all three
    if len(markers) == 0:
        markers = ["COI", "ITS2", "16S"]
    for marker in markers:
        convert(marker)


if __name__ == "__main__":
    main()
