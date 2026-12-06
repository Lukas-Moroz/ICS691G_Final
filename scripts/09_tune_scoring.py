# Step 09. Compare match, mismatch, and gap scores
# Reads the marker's references and tests genus recovery on held-out queries.
# Each query is a reference with some letters changed and a few letters added or removed,
# at three levels of difference (2%, 5%, 10%), because real ASVs rarely match a reference exactly.
# Writes ranked settings to results/week12/<MARKER>_scoring.tsv.

import argparse
import random
from pathlib import Path

from classifier import RANKS, classify, load_references
from tools import write_tsv

PROJECT = Path(__file__).resolve().parent.parent
SETTINGS = [(1, -1, -2), (2, -3, -5), (1, -3, -5), (2, -1, -2), (5, -4, -8)]  # (match, mismatch, gap)
DEFAULT_SCORING = (2, -3, -5)  # the starting scores used at the checkpoint
DIFFERENCE_LEVELS = [0.02, 0.05, 0.10]  # share of letters changed in each query
GENUS = RANKS.index("genus")
SPECIES = RANKS.index("species")


def pick_test_references(refs, how_many, generator):
    """Random references named to species, with only A/C/G/T, whose genus has
    at least one other reference (so the right answer is still in the library)."""
    count_per_genus = {}
    for ref_id in refs["ids"]:
        genus = refs["names_by_id"][ref_id][GENUS]
        count_per_genus[genus] = count_per_genus.get(genus, 0) + 1

    order = list(range(len(refs["ids"])))
    generator.shuffle(order)
    picked = []
    for k in order:
        names = refs["names_by_id"][refs["ids"][k]]
        sequence = refs["sequences"][k]
        only_acgt = sequence.count("A") + sequence.count("C") + sequence.count("G") + sequence.count("T") == len(sequence)
        if names[SPECIES] != "" and only_acgt and count_per_genus[names[GENUS]] >= 2:
            picked.append(k)
        if len(picked) == how_many:
            break
    return picked


def make_test_library(refs, picked, generator):
    """Keep the source genera and a reproducible sample of other reference sequences."""
    groups = {refs["names_by_id"][refs["ids"][k]][GENUS]: [] for k in picked}

    outside_groups = []
    for k, ref_id in enumerate(refs["ids"]):
        genus = refs["names_by_id"][ref_id][GENUS]
        if genus in groups:
            groups[genus].append(k)
        else:
            outside_groups.append(k)

    selected = set(picked)
    for relatives in groups.values():
        selected.update(generator.sample(relatives, min(20, len(relatives))))
    selected.update(generator.sample(outside_groups, min(2000, len(outside_groups))))
    indices = sorted(selected)

    # Keep the encoded sequences and restrict the offsets used by the scorer.
    small = dict(refs)
    small["ids"] = [refs["ids"][k] for k in indices]
    small["sequences"] = [refs["sequences"][k] for k in indices]
    small["starts"] = refs["starts"][indices]
    small["ends"] = refs["ends"][indices]
    position = {original: k for k, original in enumerate(indices)}
    return small, [position[k] for k in picked]


def rank_setting(row):
    """Prefer more correct genera, fewer wrong genera, more top hits in the right genus,
    then the starting scores."""
    scoring = row["match"], row["mismatch"], row["gap"]
    return -row["genus_correct"], row["genus_wrong"], -row["top_hit_right_genus"], scoring != DEFAULT_SCORING


def mutate(sequence, rate, generator):
    """Change about `rate` of the letters to a different letter, then add or remove
    one letter for every ten changes (so the gap score matters too)."""
    letters = list(sequence)
    changes = round(rate * len(letters))
    for position in generator.sample(range(len(letters)), changes):
        choices = "ACGT".replace(letters[position], "")
        letters[position] = generator.choice(choices)
    for k in range(max(1, changes // 10)):
        position = generator.randrange(len(letters))
        if generator.random() < 0.5:
            del letters[position]
        else:
            letters.insert(position, generator.choice("ACGT"))
    return "".join(letters)


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    parser.add_argument("--queries", type=int, default=100, help="held-out references per difference level")
    args = parser.parse_args()

    # 1. Select named references and make changed copies at each difference level.
    generator = random.Random(1)
    refs = load_references(PROJECT / "data" / "reference" / args.marker)
    picked = pick_test_references(refs, args.queries, generator)
    if not picked:
        parser.error("No named reference has a same-genus relative")
    refs, picked = make_test_library(refs, picked, generator)
    print(f"{args.marker}: {len(picked)} held-out queries x {len(DIFFERENCE_LEVELS)} levels "
          f"against {len(refs['ids'])} references", flush=True)
    queries = []
    for rate in DIFFERENCE_LEVELS:
        for k in picked:
            queries.append((rate, k, mutate(refs["sequences"][k], rate, generator)))

    # 2. Test each scoring combination with the original reference held out.
    rows = []
    for match, mismatch, gap in SETTINGS:
        result = {"match": match, "mismatch": mismatch, "gap": gap, "queries": len(queries),
                  "references": len(refs["ids"]), "genus_correct": 0, "genus_wrong": 0, "genus_unassigned": 0,
                  "top_hit_right_genus": 0}
        for rate in DIFFERENCE_LEVELS:
            result["correct_at_" + str(round(100 * rate)) + "pct"] = 0
        for rate, k, query in queries:
            row = classify(query, refs, match, mismatch, gap, skip=k)
            true_genus = refs["names_by_id"][refs["ids"][k]][GENUS]
            # Did the best-scoring reference come from the right genus? (ignores the identity cutoffs)
            if refs["names_by_id"][row["best_ref_id"]][GENUS] == true_genus:
                result["top_hit_right_genus"] += 1
            if row["genus"] == "":
                result["genus_unassigned"] += 1
            elif row["genus"] == true_genus:
                result["genus_correct"] += 1
                result["correct_at_" + str(round(100 * rate)) + "pct"] += 1
            else:
                result["genus_wrong"] += 1
        result["percent_correct"] = round(100 * result["genus_correct"] / len(queries), 1)
        print(result, flush=True)
        rows.append(result)

    # 3. Rank settings by genus recovery and save the comparison.
    rows.sort(key=rank_setting)
    write_tsv(PROJECT / "results" / "week12" / (args.marker + "_scoring.tsv"), list(rows[0]), rows)
    best = rows[0]
    print(f"Selected score: {best['match']}/{best['mismatch']}/{best['gap']}")


if __name__ == "__main__":
    main()
