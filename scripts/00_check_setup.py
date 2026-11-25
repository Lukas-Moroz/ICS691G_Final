"""
00_check_setup.py — Is this computer ready to run the project?

WHAT THIS SCRIPT DOES
    It checks, one item at a time, that every tool the pipeline needs is installed,
    and prints OK or MISSING next to each one:
      1. the Python packages (numpy, numba, pandas, matplotlib)
      2. cutadapt, the program that cuts PCR primers off the reads
      3. R and its DADA2 package, which turn reads into ASVs
      4. free disk space (the raw reads are about 12 GB)

WHY IT EXISTS
    Running a long pipeline and having it crash two hours in because one tool is
    missing is painful. This check takes a few seconds, so run it first on any new
    computer (your laptop, or Koa).

HOW TO RUN IT (from the project folder)
    .venv/bin/python scripts/00_check_setup.py
"""

import importlib
import shutil
import subprocess
import sys
from pathlib import Path

PROJECT_FOLDER = Path(__file__).resolve().parent.parent

# The raw reads are ~12 GB in total, but the scripts handle one marker at a time
# (the biggest, 16S, is ~5 GB of reads plus ~5-7 GB of temporary files).
MINIMUM_FREE_GIGABYTES = 15


def check_python_package(package_name):
    """
    Try to import one Python package.

    Input:  the package name, for example "numpy".
    Output: (True, version text) if it imports, (False, error text) if not.
    """
    try:
        package = importlib.import_module(package_name)
    except ImportError as error:
        return False, str(error)
    version = getattr(package, "__version__", "unknown version")
    return True, version


def check_command(command_words):
    """
    Run a small command (like "cutadapt --version") and capture what it prints.

    Input:  the command as a list of words, for example ["cutadapt", "--version"].
    Output: (True, first line of output) if the command worked,
            (False, an explanation) if it could not run.
    """
    try:
        finished = subprocess.run(command_words, capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        return False, "command not found"
    except subprocess.TimeoutExpired:
        return False, "command took too long"

    if finished.returncode != 0:
        return False, finished.stderr.strip()

    output_text = finished.stdout.strip()
    if output_text == "":
        output_text = finished.stderr.strip()
    first_line = output_text.split("\n")[0]
    return True, first_line


def print_result(label, worked, detail):
    """Print one line of the checklist, for example:  [OK]      numpy  (2.5.5)"""
    if worked:
        status = "[OK]     "
    else:
        status = "[MISSING]"
    print(status + " " + label + "  (" + detail + ")")


def main():
    print("Checking the setup for the Hawaiian forest bird project...")
    print("Python being used: " + sys.executable)
    print("")
    everything_ok = True

    # 1. Python packages
    for package_name in ["numpy", "numba", "pandas", "matplotlib"]:
        worked, detail = check_python_package(package_name)
        print_result("Python package " + package_name, worked, detail)
        if not worked:
            everything_ok = False

    # 2. cutadapt is installed inside the same environment as this Python,
    #    so we look for it in the same "bin" folder as the Python program.
    cutadapt_program = str(Path(sys.executable).parent / "cutadapt")
    worked, detail = check_command([cutadapt_program, "--version"])
    print_result("cutadapt", worked, detail)
    if not worked:
        everything_ok = False

    # 3. R and the DADA2 package
    worked, detail = check_command(["Rscript", "--version"])
    print_result("R (Rscript)", worked, detail)
    if not worked:
        everything_ok = False
    else:
        r_code = 'cat(as.character(packageVersion("dada2")))'
        worked, detail = check_command(["Rscript", "-e", r_code])
        print_result("R package dada2", worked, detail)
        if not worked:
            everything_ok = False

    # 4. Free disk space in the project folder
    disk = shutil.disk_usage(PROJECT_FOLDER)
    free_gigabytes = disk.free / 1_000_000_000
    enough_space = free_gigabytes >= MINIMUM_FREE_GIGABYTES
    detail = str(round(free_gigabytes, 1)) + " GB free; want at least " + str(MINIMUM_FREE_GIGABYTES)
    print_result("Disk space", enough_space, detail)
    if not enough_space:
        everything_ok = False

    print("")
    if everything_ok:
        print("Everything is ready.")
    else:
        print("Something is missing. Fix the MISSING lines above before running the pipeline.")
        sys.exit(1)


if __name__ == "__main__":
    main()
