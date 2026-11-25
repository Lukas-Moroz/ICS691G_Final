"""
12_checkpoint_demo.py — Week 13 checkpoint: print the results as a readable report.

WHAT THIS SCRIPT DOES
    It reads results/checkpoint/bird_asv_taxonomy.tsv (from script 11) and prints, for each
    demo bird:
      * who the bird is: species, island, feeding guild, native or introduced
      * its most common arthropods (COI), plants (ITS2) and bacteria (16S), with read
        counts and how similar each ASV is to its best reference match (% identity)
    Then two extra checks:
      * A biology sanity check. ʻApapane drink nectar, mostly from ʻōhiʻa lehua
        (Metrosideros), so the nectar-feeders' plant DNA should include Metrosideros.
      * One Smith-Waterman alignment drawn out letter by letter, to show the method at
        work. This uses Codex's src/smith_waterman.py (task X2).
    The same text is saved to results/checkpoint/checkpoint_report.txt.

HOW TO RUN IT (from the project folder; needs script 11 to have run)
    .venv/bin/python scripts/12_checkpoint_demo.py
    .venv/bin/python scripts/12_checkpoint_demo.py --smoke-test
"""

import argparse
import sys
from pathlib import Path

from table_tools import read_fasta, read_tsv

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
MARKERS = ["COI", "ITS2", "16S"]
RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
MARKER_TITLES = {"COI": "COI (arthropods eaten)", "ITS2": "ITS2 (plants eaten)", "16S": "16S (gut bacteria)"}
ISLAND_NAMES = {"Kauai": "Kauaʻi", "Oahu": "Oʻahu", "Maui": "Maui", "Hawaii": "Hawaiʻi Island"}
ROWS_PER_MARKER = 5


def taxonomy_label(row):
    """
    A short readable name for a classified ASV: its lowest three named ranks.
    Example: "Insecta > Lepidoptera > Geometridae". An ASV with no name is "unassigned".
    """
    named = []
    for rank in RANKS:
        if row[rank] != "":
            named.append(row[rank])
    if len(named) == 0:
        return "unassigned"
    return " > ".join(named[-3:])


def group_rows_by_bird(linked_rows):
    """Split the linked rows into one list per bird, keeping the original order of birds."""
    bird_order = []
    rows_by_bird = {}
    for row in linked_rows:
        name = row["sample_name"]
        if name not in rows_by_bird:
            bird_order.append(name)
            rows_by_bird[name] = []
        rows_by_bird[name].append(row)
    return bird_order, rows_by_bird


def ohia_check(rows_for_bird):
    """Did this bird's plant DNA (ITS2) include ʻōhiʻa (genus Metrosideros)? "yes", "no", or "ITS2 not classified"."""
    saw_its2 = False
    for row in rows_for_bird:
        if row["marker"] == "ITS2":
            saw_its2 = True
            if row["genus"] == "Metrosideros":
                return "yes"
    if not saw_its2:
        return "ITS2 not classified"
    return "no"


def format_bird(rows_for_bird):
    """The report lines for one bird."""
    first = rows_for_bird[0]
    lines = ["=== " + first["species_common"] + " (" + first["species_code"] + ") · "
             + ISLAND_NAMES.get(first["island"], first["island"]) + " · " + first["foraging_guild"]
             + " · " + first["native_status"] + " · sample " + first["sample_name"] + " ==="]
    for marker in MARKERS:
        marker_rows = []
        for row in rows_for_bird:
            if row["marker"] == marker:
                marker_rows.append(row)
        if len(marker_rows) == 0:
            continue
        lines.append("  " + MARKER_TITLES[marker])
        for row in marker_rows[:ROWS_PER_MARKER]:
            lines.append("    " + "{:,}".format(int(row["reads"])).rjust(7) + " reads ("
                         + (row["percent_of_bird_reads"] + "%)").ljust(7) + " " + row["asv_id"] + "  "
                         + taxonomy_label(row) + "  [" + row["percent_identity"] + "% identity]")
    if first["foraging_guild"] == "Nectarivore":
        lines.append("  Nectar-feeder check: ʻōhiʻa (Metrosideros) in the plant DNA? " + ohia_check(rows_for_bird))
    lines.append("")
    return lines


def format_report(linked_rows):
    """All report lines: one block per bird."""
    lines = ["Checkpoint demo: Smith-Waterman identifications linked to individual birds", ""]
    bird_order, rows_by_bird = group_rows_by_bird(linked_rows)
    for name in bird_order:
        lines.extend(format_bird(rows_by_bird[name]))
    return lines


def find_sequence(fasta_path, wanted_id):
    """Read a FASTA file line by line until the wanted ID, and return its sequence ("" if missing)."""
    found = False
    pieces = []
    with open(fasta_path, encoding="utf-8") as fasta_file:
        for line in fasta_file:
            line = line.strip()
            if line.startswith(">"):
                if found:
                    break
                found = line[1:].split()[0] == wanted_id
            elif found:
                pieces.append(line)
    return "".join(pieces)


def draw_one_alignment(row, classification_settings, demo_folder, library_name):
    """
    Draw the alignment between one ASV and its best reference match, using Codex's code.
    Codex's modules are imported here, not at the top of the file, so the rest of the
    report still works before Codex's code exists.
    """
    if not (PROJECT_FOLDER / "src" / "smith_waterman.py").exists():
        return ["(The alignment drawing needs Codex's src/smith_waterman.py, task X2.)"]
    sys.path.insert(0, str(PROJECT_FOLDER / "src"))
    import fasta_tools
    import smith_waterman

    marker = row["marker"]
    asv_sequence = find_sequence(demo_folder / (marker + "_demo_asvs.fasta"), row["asv_id"])
    reference_sequence = find_sequence(PROJECT_FOLDER / "data" / "reference" / marker / (library_name + ".fasta"),
                                       row["best_ref_id"])
    if classification_settings["strand"] == "-":
        asv_sequence = fasta_tools.reverse_complement(asv_sequence)
    alignment = smith_waterman.align(asv_sequence, reference_sequence,
                                     int(classification_settings["match"]),
                                     int(classification_settings["mismatch"]),
                                     int(classification_settings["gap"]))
    return ["One alignment, drawn out: " + row["asv_id"] + " (top) vs reference " + row["best_ref_id"]
            + " (bottom), score " + str(alignment.score) + ", " + str(round(alignment.percent_identity, 1))
            + "% identity", alignment.pretty(), ""]


def main():
    parser = argparse.ArgumentParser(description="Print the checkpoint demo report.")
    parser.add_argument("--smoke-test", action="store_true", help="use the smoke-test files")
    arguments = parser.parse_args()

    if arguments.smoke_test:
        demo_folder = PROJECT_FOLDER / "data" / "smoke" / "demo"
        checkpoint_folder = PROJECT_FOLDER / "results" / "smoke" / "checkpoint"
        library_name = "smoke_reference"
    else:
        demo_folder = PROJECT_FOLDER / "data" / "demo"
        checkpoint_folder = PROJECT_FOLDER / "results" / "checkpoint"
        library_name = "reference"

    linked_rows = read_tsv(checkpoint_folder / "bird_asv_taxonomy.tsv")
    if len(linked_rows) == 0:
        raise SystemExit("bird_asv_taxonomy.tsv is empty. Run scripts 10 and 11 first.")
    lines = format_report(linked_rows)

    # Draw the alignment of the first bird's most common classified ASV.
    first_row = linked_rows[0]
    classification_rows = read_tsv(checkpoint_folder / (first_row["marker"] + "_classifications.tsv"))
    for classification in classification_rows:
        if classification["asv_id"] == first_row["asv_id"]:
            lines.extend(draw_one_alignment(first_row, classification, demo_folder, library_name))

    report_text = "\n".join(lines) + "\n"
    (checkpoint_folder / "checkpoint_report.txt").write_text(report_text, encoding="utf-8")
    print(report_text)
    print("Saved to " + str((checkpoint_folder / "checkpoint_report.txt").relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
