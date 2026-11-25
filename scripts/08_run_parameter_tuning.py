"""
08_run_parameter_tuning.py — Week 12: test which scoring settings identify sequences best.

THE IDEA (a "hide the answer" test)
    Smith-Waterman needs three numbers: points for a match, a penalty for a mismatch,
    and a penalty for a gap. Different settings can give different answers, so we test
    them on sequences whose answer we already know:
      1. Codex's make_mock_queries.py takes real reference sequences, copies some of them,
         changes about 1% of their letters (like small natural differences), and then
         REMOVES the originals from the library. The exact answer is hidden, but the
         relatives (same genus) are still there.
      2. Codex's evaluate_parameters.py classifies every copy with each scoring setting
         and counts, at every rank, how often the answer is correct, wrong, or left
         unassigned.
      3. This script runs both for each marker and ranks the settings with this rule:
            best = the highest % correct at the GENUS level;
            if two settings tie, the one with fewer WRONG genus calls wins.
         (A wrong name is worse than no name, because it would mislead the analysis.)

    This script does NOT change config/scoring.tsv. You look at the ranking and type
    the chosen setting into config/scoring.tsv yourself, with a one-line reason.

HOW TO RUN IT (from the project folder; needs Codex's task X7)
    .venv/bin/python scripts/08_run_parameter_tuning.py               # all markers (hours)
    .venv/bin/python scripts/08_run_parameter_tuning.py --marker COI
    .venv/bin/python scripts/08_run_parameter_tuning.py --smoke-test  # 5 genera, 5 queries,
                                                                      # 2 settings, per marker

OUTPUT
    data/week12/<MARKER>/                         the test library, queries and true answers
    results/week12/<MARKER>_parameter_comparison.tsv   written by evaluate_parameters.py
    results/week12/<MARKER>_query_details.tsv          written by evaluate_parameters.py
    results/week12/<MARKER>_ranking.txt                the ranking printed by this script
    With --smoke-test, "data/" becomes "data/smoke/" and "results/" becomes "results/smoke/".
"""

import argparse
import subprocess
import sys
from pathlib import Path

from table_tools import read_tsv

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
MAKE_MOCK_SCRIPT = PROJECT_FOLDER / "scripts" / "make_mock_queries.py"      # Codex, task X7
EVALUATE_SCRIPT = PROJECT_FOLDER / "scripts" / "evaluate_parameters.py"     # Codex, task X7

FULL_RUN = {"genera": "200", "queries": "50"}
SMOKE_TEST = {"genera": "5", "queries": "5", "max_settings": "2"}


def check_codex_tools_exist():
    """Stop with a clear message if Codex's Week 12 tools are not in the project yet."""
    for script in [MAKE_MOCK_SCRIPT, EVALUATE_SCRIPT]:
        if not script.exists():
            raise SystemExit("Waiting for Codex task X7: " + str(script.relative_to(PROJECT_FOLDER))
                             + " does not exist yet.")


def run_step(command):
    """Run one command, showing its output as it goes; stop if it fails."""
    print("$ " + " ".join(command))
    subprocess.run(command, check=True)


def make_mock_queries(marker, data_folder, sizes):
    """Step 1: build the test library and the queries with hidden answers."""
    reference_folder = PROJECT_FOLDER / "data" / "reference" / marker
    output_folder = data_folder / "week12" / marker
    run_step([sys.executable, str(MAKE_MOCK_SCRIPT),
              "--reference-fasta", str(reference_folder / "reference.fasta"),
              "--reference-taxonomy", str(reference_folder / "reference_taxonomy.tsv"),
              "--output-folder", str(output_folder),
              "--genera", sizes["genera"], "--queries", sizes["queries"],
              "--substitution-rate", "0.01", "--seed", "1"])
    return output_folder


def evaluate_settings(marker, mock_folder, results_folder, sizes):
    """Step 2: classify every query with every scoring setting and count the outcomes."""
    command = [sys.executable, str(EVALUATE_SCRIPT),
               "--library-fasta", str(mock_folder / "mini_library.fasta"),
               "--library-taxonomy", str(mock_folder / "mini_library.tsv"),
               "--queries", str(mock_folder / "queries.fasta"),
               "--truth", str(mock_folder / "truth.tsv"),
               "--marker", marker,
               "--output-folder", str(results_folder),
               "--fast"]
    if "max_settings" in sizes:
        command.extend(["--max-settings", sizes["max_settings"]])
    run_step(command)
    return results_folder / (marker + "_parameter_comparison.tsv")


def genus_level_score(setting):
    """
    Sorting rule for the ranking: higher genus % correct first; on a tie, fewer wrong calls.
    (Python sorts from small to large, so % correct is made negative to put the best first.)
    """
    return (-setting["percent_correct"], setting["wrong"])


def rank_settings(comparison_rows):
    """
    Step 3: rank the scoring settings by their genus-level results.

    Input:  rows of <MARKER>_parameter_comparison.tsv (one row per setting and rank)
    Output: a list of settings, best first, each like
            {"match": "2", "mismatch": "-3", "gap": "-5", "percent_correct": 84.0, "wrong": 2,
             "unassigned": 6, "queries": 50}
    """
    settings = []
    for row in comparison_rows:
        if row["rank"] != "genus":
            continue
        settings.append({
            "match": row["match"], "mismatch": row["mismatch"], "gap": row["gap"],
            "percent_correct": float(row["percent_correct"]),
            "wrong": int(row["wrong"]), "unassigned": int(row["unassigned"]),
            "queries": int(row["queries"]),
        })
    settings.sort(key=genus_level_score)
    return settings


def format_ranking(marker, settings):
    """Turn the ranked settings into readable lines of text."""
    lines = [marker + ": scoring settings ranked by genus-level results (best first)",
             "   match  mismatch  gap   genus correct   wrong   unassigned"]
    for setting in settings:
        lines.append("   " + setting["match"].rjust(5) + setting["mismatch"].rjust(10) + setting["gap"].rjust(5)
                     + (str(setting["percent_correct"]) + "%").rjust(16)
                     + str(setting["wrong"]).rjust(8) + str(setting["unassigned"]).rjust(13))
    if len(settings) > 0:
        best = settings[0]
        lines.append("   Suggested for config/scoring.tsv: match " + best["match"] + ", mismatch "
                     + best["mismatch"] + ", gap " + best["gap"])
    return lines


def main():
    parser = argparse.ArgumentParser(description="Week 12: compare scoring settings on queries with known answers.")
    parser.add_argument("--marker", choices=["COI", "ITS2", "16S"], help="only this marker (default: all three)")
    parser.add_argument("--smoke-test", action="store_true", help="tiny run: 5 genera, 5 queries, 2 settings")
    arguments = parser.parse_args()
    check_codex_tools_exist()

    if arguments.marker is None:
        markers = ["COI", "ITS2", "16S"]
    else:
        markers = [arguments.marker]
    if arguments.smoke_test:
        data_folder = PROJECT_FOLDER / "data" / "smoke"
        results_folder = PROJECT_FOLDER / "results" / "smoke" / "week12"
        sizes = SMOKE_TEST
    else:
        data_folder = PROJECT_FOLDER / "data"
        results_folder = PROJECT_FOLDER / "results" / "week12"
        sizes = FULL_RUN
    results_folder.mkdir(parents=True, exist_ok=True)

    for marker in markers:
        mock_folder = make_mock_queries(marker, data_folder, sizes)
        comparison_file = evaluate_settings(marker, mock_folder, results_folder, sizes)
        lines = format_ranking(marker, rank_settings(read_tsv(comparison_file)))
        (results_folder / (marker + "_ranking.txt")).write_text("\n".join(lines) + "\n", encoding="utf-8")
        print("")
        print("\n".join(lines))
        print("")
    print("Next: choose a setting per marker and type it into config/scoring.tsv, with a reason.")


if __name__ == "__main__":
    main()
