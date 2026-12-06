# Step 11. Compare my Smith–Waterman results with the published ones
# The paper's ASV table is not public, so ASVs cannot be matched one by one. Instead this
# step recomputes every number the paper reports (config/published_results.tsv): ASV counts,
# how deeply ASVs were named, how many birds ate the main diet taxa, the main bacterial phyla,
# and the PERMANOVA R2 values from step 10.
# Writes paper_comparison.tsv and figure5_paper_comparison.png to results/final/ (or --out).

import argparse
import importlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # draw to files, no window
import matplotlib.pyplot as plt

from tools import read_tsv, write_tsv

PROJECT = Path(__file__).resolve().parent.parent
compare_birds = importlib.import_module("10_compare_birds")  # for is_target_taxon and the colors


# Load one marker's observations
def load_marker(marker, study_birds):
    """Return the target ASVs (id -> classification row) and the study birds' counts
    as {sample: {asv_id: reads}}. Non-target ASVs (e.g. chloroplasts) are left out, as in the paper."""
    target = {}
    for row in read_tsv(PROJECT / "data" / "processed" / marker / "classifications.tsv"):
        if compare_birds.is_target_taxon(marker, row):
            target[row["asv_id"]] = row
    counts = {}
    for row in read_tsv(PROJECT / "data" / "processed" / marker / "asv_counts.tsv"):
        if row["sample_name"] in study_birds and row["asv_id"] in target:
            counts.setdefault(row["sample_name"], {})[row["asv_id"]] = int(row["reads"])
    return target, counts


# One function per kind of published number
def percent_asvs_named_to(target, rank):
    named = 0
    for row in target.values():
        if row[rank] != "":
            named = named + 1
    return 100 * named / len(target)


def percent_reads_named_to(target, counts, rank):
    named = 0
    total = 0
    for sample in counts:
        for asv_id, reads in counts[sample].items():
            total = total + reads
            if target[asv_id][rank] != "":
                named = named + reads
    return 100 * named / total


def percent_of_birds(target, counts, rank, taxon):
    """Share of birds with at least one ASV of this taxon."""
    with_taxon = 0
    for sample in counts:
        for asv_id in counts[sample]:
            if target[asv_id][rank] == taxon:
                with_taxon = with_taxon + 1
                break
    return 100 * with_taxon / len(counts)


def mean_percent_reads(target, counts, rank, taxon):
    """Each bird's share of reads from this taxon, averaged over birds."""
    total_share = 0
    for sample in counts:
        bird_reads = 0
        taxon_reads = 0
        for asv_id, reads in counts[sample].items():
            bird_reads = bird_reads + reads
            if target[asv_id][rank] == taxon:
                taxon_reads = taxon_reads + reads
        total_share = total_share + taxon_reads / bird_reads
    return 100 * total_share / len(counts)


# Figure
def figure_taxa(rows, output):
    """Figure 5: published vs. my values for the diet taxa and bacterial phyla."""
    taxa_rows = []
    for row in rows:
        if row["measure"] in ("percent_of_birds", "mean_percent_reads") and row["mine"] != "":
            taxa_rows.append(row)
    figure, axis = plt.subplots(figsize=(7, 0.45 * len(taxa_rows) + 1.2))
    names = []
    for k in range(len(taxa_rows)):
        row = taxa_rows[k]
        axis.barh(k - 0.19, float(row["published"]), height=0.36, color=compare_birds.GRAY)
        axis.barh(k + 0.19, float(row["mine"]), height=0.36, color=compare_birds.BLUE)
        axis.text(float(row["mine"]) + 1, k + 0.19, str(round(float(row["mine"]))), va="center",
                  fontsize=8, color=compare_birds.INK)
        axis.text(float(row["published"]) + 1, k - 0.19, row["published"], va="center",
                  fontsize=8, color=compare_birds.INK)
        what = "mean % of reads"
        if row["measure"] == "percent_of_birds":
            what = "% of birds"
        names.append(row["marker"] + "  " + row["item"].split(":")[1] + "  (" + what + ")")
    axis.set_yticks(range(len(taxa_rows)), names, fontsize=8)
    axis.invert_yaxis()
    axis.set_xlim(0, 105)
    axis.set_xlabel("%")
    axis.barh(0, 0, color=compare_birds.GRAY, label="Costantini et al. 2024")
    axis.barh(0, 0, color=compare_birds.BLUE, label="this project (Smith–Waterman)")
    axis.legend(frameon=False, fontsize=8, loc="lower right")
    axis.spines[["top", "right"]].set_visible(False)
    figure.suptitle("Figure 5. Main diet taxa and bacterial phyla: published vs. this project",
                    x=0.01, ha="left", fontsize=11)
    figure.tight_layout()
    figure.savefig(output / "figure5_paper_comparison.png", dpi=200)


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="results/final", help="folder with step 10's permanova.tsv")
    args = parser.parse_args()
    output = PROJECT / args.out

    # 1. Load the study birds and step 10's PERMANOVA table.
    study_birds = set()
    for bird in read_tsv(PROJECT / "data" / "processed" / "birds.tsv"):
        if bird["include_in_study"] == "yes":
            study_birds.add(bird["sample_name"])
    r2_of = {}
    for row in read_tsv(output / "permanova.tsv"):
        r2_of[(row["marker"], row["factor"])] = row["R2"]

    # 2. Recompute each published number from my classifications.
    rows = []
    loaded = {}
    for row in read_tsv(PROJECT / "config" / "published_results.tsv"):
        marker = row["marker"]
        if not (PROJECT / "data" / "processed" / marker / "classifications.tsv").is_file():
            continue
        if marker not in loaded:
            loaded[marker] = load_marker(marker, study_birds)
        target, counts = loaded[marker]
        measure = row["measure"]
        item = row["item"]
        if measure == "asv_count":
            mine = len(target)
        elif measure == "percent_asvs_named_to":
            mine = percent_asvs_named_to(target, item)
        elif measure == "percent_reads_named_to":
            mine = percent_reads_named_to(target, counts, item)
        elif measure == "permanova_R2":
            mine = r2_of.get((marker, item), "")
        else:
            rank, taxon = item.split(":")
            if measure == "percent_of_birds":
                mine = percent_of_birds(target, counts, rank, taxon)
            else:
                mine = mean_percent_reads(target, counts, rank, taxon)
        if isinstance(mine, float):
            mine = round(mine, 1)
        rows.append({"marker": marker, "measure": measure, "item": item, "published": row["published"],
                     "mine": mine, "birds": len(counts), "note": row["note"]})
        print(marker, measure, item, "published:", row["published"], "mine:", mine)

    # 3. Save the table and the taxa figure.
    write_tsv(output / "paper_comparison.tsv", list(rows[0].keys()), rows)
    figure_taxa(rows, output)
    print("Wrote paper_comparison.tsv and figure5_paper_comparison.png to", output)


if __name__ == "__main__":
    main()
