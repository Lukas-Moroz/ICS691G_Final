"""
script_loader.py — Lets the tests load our numbered pipeline scripts.

WHY THIS IS NEEDED
    Python can only `import` a file whose name is a valid Python name, and a name
    cannot start with a digit. So `import 02_build_bird_table` is a syntax error.
    This helper loads a script straight from its file path instead.

    Loading a script does NOT run the pipeline step. Every script only calls main()
    inside `if __name__ == "__main__":`, which is false when the file is loaded here.
"""

import importlib.util
import sys
from pathlib import Path

SCRIPTS_FOLDER = Path(__file__).resolve().parent.parent / "scripts"

# Some scripts import helpers that live next to them (for example download_tools.py),
# so the scripts folder must be on Python's search path.
sys.path.insert(0, str(SCRIPTS_FOLDER))


def load_script(file_name):
    """
    Load one script from the scripts/ folder and return it as a module.

    Example:  bird_table = load_script("02_build_bird_table.py")
              bird_table.band_from_sample_name("1711-72698-032616-16S")
    """
    path = SCRIPTS_FOLDER / file_name
    module_name = "script_" + path.stem.replace("-", "_")
    specification = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module
