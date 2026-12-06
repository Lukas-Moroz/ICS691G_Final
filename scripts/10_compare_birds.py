# Step 10. Compare diet and microbiome profiles across birds
# Reads birds.tsv, ASV counts, and classifications for each marker.
# Writes bird_taxa.tsv, permanova.tsv, and four figures to results/final/ (or --out).
#
# Each grouping gets two p-values:
#   p_value         shuffle the labels over all birds (the plain PERMANOVA test)
#   p_controlled    shuffle only inside a block: island labels only among birds of the same
#                   species, guild and native status only among birds of the same island.
#                   Many species live on one island, so this asks "does island still matter
#                   for the same species?" and "does guild still matter on the same island?"

import argparse
import random
from pathlib import Path

import numpy
import matplotlib
matplotlib.use("Agg")  # draw to files, no window
import matplotlib.pyplot as plt

from classifier import RANKS
from tools import read_tsv, write_tsv

PROJECT = Path(__file__).resolve().parent.parent
MARKERS = ["COI", "ITS2", "16S"]
MARKER_LABELS = {"COI": "COI (arthropods)", "ITS2": "ITS2 (plants)", "16S": "16S (bacteria)"}
FACTORS = ["island", "foraging_guild", "native_status"]
FACTOR_LABELS = {"island": "Island", "foraging_guild": "Feeding guild", "native_status": "Native status"}
CONTROL_FOR = {"island": "species_code", "foraging_guild": "island", "native_status": "island"}
ISLANDS = ["Kauai", "Oahu", "Maui", "Hawaii"]  # west to east
PERMUTATIONS = 999

# Colors (light chart surface): within = blue, between = orange; factors = blue/orange/aqua.
BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"
GRAY = "#c3c2b7"
INK = "#52514e"
RANK_BLUES = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]


# Join taxonomic assignments to study birds
def is_target_taxon(marker, row):
    """Apply the paper's taxon exclusions before comparing birds."""
    if marker == "16S":
        return row["kingdom"] != "Archaea" and not any(
            row[rank].lower() in ("chloroplast", "mitochondria") for rank in RANKS
        )
    return marker != "COI" or row["kingdom"] != "Fungi"


def make_profiles(marker, rank, birds_by_name, linked_rows):
    """Return {sample_name: set of taxa} for one marker, and add rows to linked_rows."""
    taxon_of_asv = {}
    for row in read_tsv(PROJECT / "data" / "processed" / marker / "classifications.tsv"):
        if row[rank] != "" and is_target_taxon(marker, row):
            taxon_of_asv[row["asv_id"]] = row[rank]

    profiles = {}
    reads = {}
    for row in read_tsv(PROJECT / "data" / "processed" / marker / "asv_counts.tsv"):
        sample = row["sample_name"]
        if sample not in birds_by_name or row["asv_id"] not in taxon_of_asv:
            continue
        taxon = taxon_of_asv[row["asv_id"]]
        if sample not in profiles:
            profiles[sample] = set()
        profiles[sample].add(taxon)
        key = (sample, taxon)
        reads[key] = reads.get(key, 0) + int(row["reads"])

    for (sample, taxon), count in sorted(reads.items()):
        bird = birds_by_name[sample]
        linked_rows.append({"marker": marker, "sample_name": sample, "species": bird["species_common"],
                            "island": bird["island"], "rank": rank, "taxon": taxon, "reads": count})
    return profiles


# Measure dissimilarity and test group differences
def jaccard_distance(set1, set2):
    """1 - shared / total. 0 means the same taxa, 1 means none in common."""
    shared = len(set1 & set2)
    either = len(set1 | set2)
    return 1 - shared / either


def distance_matrix(profiles, samples):
    """Jaccard distance between every pair of birds, as a list of lists."""
    matrix = []
    for a in samples:
        row = []
        for b in samples:
            row.append(jaccard_distance(profiles[a], profiles[b]))
        matrix.append(row)
    return matrix


def permanova(matrix, labels):
    """Return (R2, pseudo-F) for one grouping of the birds.
    Total spread = sum of squared distances / number of birds.
    Within-group spread = the same, computed inside each group and added up.
    R2 = the share of the total spread that lies BETWEEN the groups."""
    n = len(labels)
    total = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            total = total + matrix[i][j] ** 2
    total = total / n

    groups = sorted(set(labels))
    within = 0.0
    for group in groups:
        members = []
        for i in range(n):
            if labels[i] == group:
                members.append(i)
        group_sum = 0.0
        for x in range(len(members)):
            for y in range(x + 1, len(members)):
                group_sum = group_sum + matrix[members[x]][members[y]] ** 2
        within = within + group_sum / len(members)

    between = total - within
    r2 = between / total
    f = (between / (len(groups) - 1)) / (within / (n - len(groups)))
    return r2, f


def shuffle_within(labels, blocks, generator):
    """Shuffle the labels, but only swap them between birds in the same block."""
    shuffled = list(labels)
    for block in sorted(set(blocks)):
        positions = []
        for i in range(len(blocks)):
            if blocks[i] == block:
                positions.append(i)
        values = []
        for i in positions:
            values.append(labels[i])
        generator.shuffle(values)
        for k in range(len(positions)):
            shuffled[positions[k]] = values[k]
    return shuffled


def permanova_p_value(matrix, labels, observed_f, blocks=None):
    """Shuffle the group labels many times; p = how often chance does as well as the real labels.
    With blocks, labels are only shuffled inside each block."""
    generator = random.Random(1)
    shuffled = list(labels)
    as_big = 0
    for k in range(PERMUTATIONS):
        if blocks is None:
            generator.shuffle(shuffled)
        else:
            shuffled = shuffle_within(labels, blocks, generator)
        r2, f = permanova(matrix, shuffled)
        if f >= observed_f:
            as_big = as_big + 1
    return (as_big + 1) / (PERMUTATIONS + 1)


def birds_that_can_move(labels, blocks):
    """How many birds sit in a block that holds more than one label (only these get shuffled)."""
    labels_in_block = {}
    birds_in_block = {}
    for i in range(len(labels)):
        labels_in_block.setdefault(blocks[i], set()).add(labels[i])
        birds_in_block[blocks[i]] = birds_in_block.get(blocks[i], 0) + 1
    count = 0
    for block in labels_in_block:
        if len(labels_in_block[block]) > 1:
            count = count + birds_in_block[block]
    return count


def within_and_between(matrix, labels):
    """Split all bird-pair distances into same-group pairs and different-group pairs."""
    within = []
    between = []
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            if labels[i] == labels[j]:
                within.append(matrix[i][j])
            else:
                between.append(matrix[i][j])
    return within, between


# Draw the checkpoint figures
def figure_classification(markers, output):
    """Figure 1: how deep the classifier could name the ASVs of each marker."""
    figure, axis = plt.subplots(figsize=(8, 2.8))
    categories = ["unassigned"] + RANKS
    colors = [GRAY] + RANK_BLUES
    for m in range(len(markers)):
        rows = read_tsv(PROJECT / "data" / "processed" / markers[m] / "classifications.tsv")
        left = 0
        for c in range(len(categories)):
            count = 0
            for row in rows:
                if row["lowest_rank"] == categories[c]:
                    count = count + 1
            share = 100 * count / len(rows)
            label = None
            if m == 0:
                label = categories[c]
            axis.barh(m, share, left=left, color=colors[c], edgecolor="white", linewidth=1.5, label=label)
            left = left + share
        axis.text(101, m, str(len(rows)) + " ASVs", va="center", color=INK, fontsize=9)
    axis.set_yticks(range(len(markers)), [MARKER_LABELS[m] for m in markers])
    axis.invert_yaxis()
    axis.set_xlim(0, 115)
    axis.set_xlabel("% of classified ASVs, by the most specific rank named")
    axis.legend(ncol=8, fontsize=8, loc="upper center", bbox_to_anchor=(0.45, -0.3), frameon=False,
                handlelength=1, columnspacing=1)
    axis.spines[["top", "right"]].set_visible(False)
    axis.set_title("Figure 1. Smith-Waterman classification depth", loc="left", fontsize=11)
    figure.tight_layout()
    figure.savefig(output / "figure1_classification.png", dpi=200)


def figure_within_between(results, output):
    """Figure 2: distances between birds in the same group vs. in different groups."""
    figure, axes = plt.subplots(1, len(results), figsize=(4 * len(results), 4), sharey=True)
    if len(results) == 1:
        axes = [axes]
    for m in range(len(results)):
        marker, per_factor = results[m]
        axis = axes[m]
        for f in range(len(FACTORS)):
            within, between = per_factor[FACTORS[f]]["pairs"]
            boxes = axis.boxplot([within, between], positions=[3 * f, 3 * f + 1], widths=0.7,
                                 patch_artist=True, showfliers=False)
            boxes["boxes"][0].set_facecolor(BLUE)
            boxes["boxes"][1].set_facecolor(ORANGE)
            for median in boxes["medians"]:
                median.set_color("white")
        axis.set_xticks([0.5, 3.5, 6.5], [FACTOR_LABELS[f] for f in FACTORS], fontsize=9)
        axis.set_title(MARKER_LABELS[marker] + ", " + str(per_factor["birds"]) + " birds", fontsize=10)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Jaccard distance between two birds\n(0 = same taxa, 1 = none shared)")
    axes[0].bar(0, 0, color=BLUE, label="same group")
    axes[0].bar(0, 0, color=ORANGE, label="different groups")
    axes[0].legend(frameon=False, fontsize=9, loc="lower left")
    figure.suptitle("Figure 2. Are birds in the same group more alike?", x=0.01, ha="left", fontsize=11)
    figure.tight_layout()
    figure.savefig(output / "figure2_within_vs_between.png", dpi=200)


def figure_factor_effects(results, output):
    """Figure 3: share of the variation (R2) explained by each grouping, per marker."""
    figure, axis = plt.subplots(figsize=(7, 3.8))
    colors = [BLUE, ORANGE, AQUA]
    for m in range(len(results)):
        marker, per_factor = results[m]
        for f in range(len(FACTORS)):
            r2 = per_factor[FACTORS[f]]["r2"]
            p = per_factor[FACTORS[f]]["p"]
            x = m * 4 + f
            label = None
            if m == 0:
                label = FACTOR_LABELS[FACTORS[f]]
            axis.bar(x, 100 * r2, color=colors[f], width=0.85, label=label)
            axis.text(x, 100 * r2 + 0.3, "p=" + str(round(p, 3)), ha="center", fontsize=7, color=INK)
    axis.set_xticks([m * 4 + 1 for m in range(len(results))], [MARKER_LABELS[r[0]] for r in results])
    axis.set_ylabel("Variation explained, R² (%)")
    axis.legend(frameon=False, fontsize=9)
    axis.spines[["top", "right"]].set_visible(False)
    axis.set_title("Figure 3. Which grouping explains the most? (PERMANOVA, 999 permutations)",
                   loc="left", fontsize=11)
    figure.tight_layout()
    figure.savefig(output / "figure3_factor_effects.png", dpi=200)


def pcoa(matrix):
    """Principal coordinates: place the birds on a flat map so that map distances match the
    Jaccard distances as well as possible. Returns x, y and the % of spread on each axis."""
    d = numpy.array(matrix)
    n = len(d)
    centering = numpy.eye(n) - numpy.ones((n, n)) / n
    b = -0.5 * centering @ (d ** 2) @ centering
    values, vectors = numpy.linalg.eigh(b)  # eigenvalues come smallest first
    values = values[::-1]
    vectors = vectors[:, ::-1]
    x = vectors[:, 0] * numpy.sqrt(max(values[0], 0))
    y = vectors[:, 1] * numpy.sqrt(max(values[1], 0))
    positive = values[values > 0].sum()
    return x, y, 100 * values[0] / positive, 100 * values[1] / positive


def figure_pcoa(results, output):
    """Figure 4: one map of the birds per marker and island; that island's birds are blue."""
    islands = []
    for island in ISLANDS:
        for marker, per_factor in results:
            if island in per_factor["islands"] and island not in islands:
                islands.append(island)
    figure, axes = plt.subplots(len(results), len(islands), figsize=(2.6 * len(islands), 2.6 * len(results)),
                                squeeze=False)
    for m in range(len(results)):
        marker, per_factor = results[m]
        x, y, share_x, share_y = per_factor["pcoa"]
        for c in range(len(islands)):
            axis = axes[m][c]
            here = []
            for label in per_factor["islands"]:
                here.append(label == islands[c])
            here = numpy.array(here)
            axis.scatter(x[~here], y[~here], s=12, color=GRAY, linewidths=0)
            axis.scatter(x[here], y[here], s=16, color=BLUE, edgecolors="white", linewidths=0.6)
            axis.set_xticks([])
            axis.set_yticks([])
            if m == 0:
                axis.set_title(islands[c], fontsize=10)
            if c == 0:
                axis.set_ylabel(MARKER_LABELS[marker] + "\nPCo2 (" + str(round(share_y)) + "%)", fontsize=9)
            axis.set_xlabel("PCo1 (" + str(round(share_x)) + "%), " + str(int(here.sum())) + " birds",
                            fontsize=8, color=INK)
            axis.spines[["top", "right"]].set_visible(False)
    figure.suptitle("Figure 4. PCoA of Jaccard distances\n(blue = birds from that island)",
                    x=0.01, ha="left", fontsize=11)
    figure.tight_layout()
    figure.savefig(output / "figure4_pcoa_by_island.png", dpi=200)


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rank", default="family", choices=RANKS)
    parser.add_argument("--out", default="results/final", help="folder for the tables and figures")
    args = parser.parse_args()
    output = PROJECT / args.out
    output.mkdir(parents=True, exist_ok=True)

    # 1. Load eligible birds and find the available classifications.
    birds_by_name = {}
    for bird in read_tsv(PROJECT / "data" / "processed" / "birds.tsv"):
        if bird["include_in_study"] == "yes":
            birds_by_name[bird["sample_name"]] = bird

    # Only the markers that have been classified so far.
    markers = []
    for marker in MARKERS:
        path = PROJECT / "data" / "processed" / marker / "classifications.tsv"
        if path.is_file() and read_tsv(path):
            markers.append(marker)
    if not markers:
        parser.error("No completed classifications found. Run step 08 first.")

    # 2. Build each marker's bird profiles and test the grouping factors.
    linked_rows = []
    results = []
    stats_rows = []
    for marker in markers:
        profiles = make_profiles(marker, args.rank, birds_by_name, linked_rows)
        samples = sorted(profiles)
        matrix = distance_matrix(profiles, samples)
        per_factor = {"birds": len(samples), "pcoa": pcoa(matrix), "islands": []}
        for sample in samples:
            per_factor["islands"].append(birds_by_name[sample]["island"])
        for factor in FACTORS:
            labels = []
            blocks = []
            for sample in samples:
                labels.append(birds_by_name[sample][factor])
                blocks.append(birds_by_name[sample][CONTROL_FOR[factor]])
            r2, f = permanova(matrix, labels)
            p = permanova_p_value(matrix, labels, f)
            p_controlled = permanova_p_value(matrix, labels, f, blocks)
            within, between = within_and_between(matrix, labels)
            per_factor[factor] = {"r2": r2, "p": p, "pairs": (within, between)}
            stats_rows.append({"marker": marker, "factor": factor, "rank": args.rank, "birds": len(samples),
                               "groups": len(set(labels)), "R2": round(r2, 4), "pseudo_F": round(f, 3),
                               "p_value": round(p, 4),
                               "controlled_for": CONTROL_FOR[factor].replace("species_code", "species"),
                               "p_controlled": round(p_controlled, 4),
                               "birds_shuffled_when_controlled": birds_that_can_move(labels, blocks),
                               "mean_within": round(sum(within) / len(within), 3),
                               "mean_between": round(sum(between) / len(between), 3)})
            print(marker, factor, "R2 =", round(r2, 3), "p =", p, "p controlled =", p_controlled)
        results.append((marker, per_factor))

    # 3. Save the linked observations, statistics, and figures.
    write_tsv(output / "bird_taxa.tsv", ["marker", "sample_name", "species", "island", "rank", "taxon", "reads"],
              linked_rows)
    write_tsv(output / "permanova.tsv", list(stats_rows[0].keys()), stats_rows)
    figure_classification(markers, output)
    figure_within_between(results, output)
    figure_factor_effects(results, output)
    figure_pcoa(results, output)
    print("Wrote the tables and figures to", output)


if __name__ == "__main__":
    main()
