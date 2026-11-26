# Step 01. Download study metadata
# Uses ENA and NCBI BioSample records for PRJNA1135247.
# Writes data/raw/ena_runs.tsv and data/raw/biosamples/part_N.xml.

import time
import urllib.parse
from pathlib import Path

from tools import download_text

PROJECT = Path(__file__).resolve().parent.parent
RAW = PROJECT / "data" / "raw"
BIOPROJECT = "PRJNA1135247"


# Workflow
def main():
    (RAW / "biosamples").mkdir(parents=True, exist_ok=True)

    # 1. Fetch the ENA run table.
    fields = "run_accession,sample_accession,library_name,read_count,fastq_ftp,fastq_md5"
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + BIOPROJECT
           + "&result=read_run&format=tsv&fields=" + fields)
    run_table = download_text(url)
    (RAW / "ena_runs.tsv").write_text(run_table)

    # 2. Collect the distinct sample accessions.
    accessions = set()
    for line in run_table.strip().split("\n")[1:]:
        accessions.add(line.split("\t")[1])
    accessions = sorted(accessions)
    print(str(len(run_table.strip().split("\n")) - 1) + " runs, " + str(len(accessions)) + " samples")

    # 3. Fetch BioSample XML in batches of 150.
    for start in range(0, len(accessions), 150):
        batch = accessions[start:start + 150]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&retmode=xml&id="
               + urllib.parse.quote(",".join(batch)))
        part = start // 150 + 1
        (RAW / "biosamples" / ("part_" + str(part) + ".xml")).write_text(download_text(url))
        time.sleep(0.5)  # NCBI asks for at most 3 requests per second
    print("Saved to data/raw/")


if __name__ == "__main__":
    main()
