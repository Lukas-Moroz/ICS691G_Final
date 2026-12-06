# Step 03. Download the reference archives
# Reads links and checksums from config/sources.tsv.
# Writes BOLD, DB4Q2, and SILVA archives under data/raw/references/.

from pathlib import Path

from tools import download_file, read_tsv

PROJECT = Path(__file__).resolve().parent.parent


# Workflow
def main():
    # Look up each archive and check its checksum before reusing it.
    for source in read_tsv(PROJECT / "config" / "sources.tsv"):
        result = download_file(source["url"], PROJECT / source["saved_as"], source["expected_md5"])
        print(source["name"] + ": " + result)


if __name__ == "__main__":
    main()
