# Step 12. Where do introduced white-eyes overlap most with native honeycreepers?
# For each island and marker, compares the Warbling White-eyes with each native species
# sampled on the same island (at least 3 birds of each):
#   distance_to_white_eyes   mean Jaccard distance between a white-eye and a bird of that species
#   distance_within_species  mean distance between two birds of that species (the baseline)
#   shared_taxa_percent      % of the white-eyes' taxa on that island also found in that species
#   R2, p_value              PERMANOVA of white-eyes vs. that species
# Reads bird_taxa.tsv from step 10. Writes white_eye_overlap.tsv and figure6_white_eye_overlap.png.

import argparse
import importlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # draw to files, no window
import matplotlib.pyplot as plt

from tools import read_tsv, write_tsv

PROJECT = Path(__file__).resolve().parent.parent
compare_birds = importlib.import_module("10_compare_birds")  # Jaccard, PERMANOVA, colors
WHITE_EYE = "Warbling White-eye"
MIN_BIRDS = 3


def mean_distance_between(profiles, group1, group2):
    """Mean Jaccard distance over all pairs with one bird from each group."""
    total = 0
    for a in group1:
        for b in group2:
            total = total + compare_birds.jaccard_distance(profiles[a], profiles[b])
    return total / (len(group1) * len(group2))


def mean_distance_within(profiles, group):
    """Mean Jaccard distance over all pairs of birds inside one group."""
    total = 0
    pairs = 0
    for i in range(len(group)):
        for j in range(i + 1, len(group)):
            total = total + compare_birds.jaccard_distance(profiles[group[i]], profiles[group[j]])
            pairs = pairs + 1
    return total / pairs


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="results/final", help="folder with step 10's bird_taxa.tsv")
    args = parser.parse_args()
    output = PROJECT / args.out

    # 1. Rebuild each bird's set of taxa from step 10's table.
    profiles = {}  # (marker, sample) -> set of taxa
    species_of = {}
    island_of = {}
    for row in read_tsv(output / "bird_taxa.tsv"):
        profiles.setdefault((row["marker"], row["sample_name"]), set()).add(row["taxon"])
        species_of[row["sample_name"]] = row["species"]
        island_of[row["sample_name"]] = row["island"]
    native = set()
    for bird in read_tsv(PROJECT / "data" / "processed" / "birds.tsv"):
        if bird["native_status"] == "native":
            native.add(bird["species_common"])

    # 2. Compare the white-eyes with each native species on the same island.
    rows = []
    for marker in compare_birds.MARKERS:
        birds_in_group = {}  # (island, species) -> sample names
        marker_profiles = {}
        for (m, sample), taxa in profiles.items():
            if m == marker:
                marker_profiles[sample] = taxa
                birds_in_group.setdefault((island_of[sample], species_of[sample]), []).append(sample)
        for island in compare_birds.ISLANDS:
            white_eyes = sorted(birds_in_group.get((island, WHITE_EYE), []))
            if len(white_eyes) < MIN_BIRDS:
                continue
            white_eye_taxa = set()
            for sample in white_eyes:
                white_eye_taxa = white_eye_taxa | marker_profiles[sample]
            for (group_island, species), natives in sorted(birds_in_group.items()):
                if group_island != island or species not in native or len(natives) < MIN_BIRDS:
                    continue
                natives = sorted(natives)
                species_taxa = set()
                for sample in natives:
                    species_taxa = species_taxa | marker_profiles[sample]
                samples = white_eyes + natives
                labels = ["white-eye"] * len(white_eyes) + ["native"] * len(natives)
                matrix = compare_birds.distance_matrix(marker_profiles, samples)
                r2, f = compare_birds.permanova(matrix, labels)
                p = compare_birds.permanova_p_value(matrix, labels, f)
                rows.append({"marker": marker, "island": island, "native_species": species,
                             "white_eyes": len(white_eyes), "native_birds": len(natives),
                             "distance_to_white_eyes": round(mean_distance_between(marker_profiles, white_eyes, natives), 3),
                             "distance_within_species": round(mean_distance_within(marker_profiles, natives), 3),
                             "shared_taxa_percent": round(100 * len(white_eye_taxa & species_taxa) / len(white_eye_taxa), 1),
                             "R2": round(r2, 4), "p_value": round(p, 4)})
                print(rows[-1])
    if not rows:
        parser.error("No island has at least " + str(MIN_BIRDS) + " white-eyes and native birds of one species.")

    # 3. Save the table and draw one panel per marker.
    write_tsv(output / "white_eye_overlap.tsv", list(rows[0].keys()), rows)
    markers = []
    for row in rows:
        if row["marker"] not in markers:
            markers.append(row["marker"])
    figure, axes = plt.subplots(1, len(markers), figsize=(4.2 * len(markers), 0.32 * len(rows) / len(markers) + 2),
                                squeeze=False)
    for m in range(len(markers)):
        axis = axes[0][m]
        names = []
        k = 0
        for row in rows:
            if row["marker"] != markers[m]:
                continue
            axis.barh(k - 0.19, row["distance_within_species"], height=0.36, color=compare_birds.BLUE)
            axis.barh(k + 0.19, row["distance_to_white_eyes"], height=0.36, color=compare_birds.ORANGE)
            names.append(row["island"] + " · " + row["native_species"])
            k = k + 1
        axis.set_yticks(range(len(names)), names, fontsize=8)
        axis.invert_yaxis()
        axis.set_xlim(0, 1)
        axis.set_xlabel("mean Jaccard distance", fontsize=9)
        axis.set_title(compare_birds.MARKER_LABELS[markers[m]], fontsize=10)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0][0].barh(0, 0, color=compare_birds.BLUE, label="between two birds of the native species")
    axes[0][0].barh(0, 0, color=compare_birds.ORANGE, label="between a native bird and a white-eye")
    figure.legend(frameon=False, fontsize=8, loc="lower center", ncol=2)
    figure.suptitle("Figure 6. Native species vs. Warbling White-eyes on the same island "
                    "(shorter orange bar = more overlap)", x=0.01, ha="left", fontsize=11)
    figure.tight_layout(rect=(0, 0.06, 1, 1))
    figure.savefig(output / "figure6_white_eye_overlap.png", dpi=200)
    print("Wrote white_eye_overlap.tsv and figure6_white_eye_overlap.png to", output)


if __name__ == "__main__":
    main()
