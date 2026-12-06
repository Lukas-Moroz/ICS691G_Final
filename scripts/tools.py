# Shared file helpers
# Read and write TSV and FASTA files. Fetch and check raw inputs during setup.

import csv
import hashlib
import ssl
import time
import urllib.request

import certifi

# Python from python.org on a Mac has no list of trusted websites, so HTTPS fails.
# certifi supplies that list.
SSL_SETTINGS = ssl.create_default_context(cafile=certifi.where())


# Tables and sequences
def read_tsv(path):
    """Read a tab-separated table into a list of dictionaries (one per row)."""
    with open(path, encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def write_tsv(path, columns, rows):
    """Write a list of dictionaries as a tab-separated table."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_fasta(path):
    """Read a FASTA file into a list of (id, sequence) pairs."""
    records = []
    current_id = None
    pieces = []
    with open(path, encoding="utf-8") as file:
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                if current_id is not None:
                    records.append((current_id, "".join(pieces)))
                current_id = line[1:].split()[0]
                pieces = []
            elif line != "":
                pieces.append(line.upper())
    if current_id is not None:
        records.append((current_id, "".join(pieces)))
    return records


def write_fasta(path, records):
    """Write (id, sequence) pairs as a FASTA file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as file:
        for record_id, sequence in records:
            file.write(">" + record_id + "\n" + sequence + "\n")


# Raw input downloads
def download_text(url):
    """Download a web page and return it as text."""
    with urllib.request.urlopen(url, timeout=300, context=SSL_SETTINGS) as response:
        return response.read().decode("utf-8")


def md5_of_file(path):
    """Return the MD5 fingerprint of a file (changes if even one byte changes)."""
    fingerprint = hashlib.md5()
    with open(path, "rb") as file:
        while True:
            chunk = file.read(1024 * 1024)
            if not chunk:
                break
            fingerprint.update(chunk)
    return fingerprint.hexdigest()


def download_file(url, destination, expected_md5):
    """Download a file unless a correct copy is already there. Tries 5 times, 30 s apart
    (ENA sometimes refuses connections or cuts a download short when busy)."""
    if destination.exists() and md5_of_file(destination) == expected_md5:
        return "skipped"
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".part")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=300, context=SSL_SETTINGS) as response:
                with open(temporary, "wb") as file:
                    while True:
                        chunk = response.read(1024 * 1024)
                        if not chunk:
                            break
                        file.write(chunk)
        except OSError as error:
            print("  download failed, trying again:", error)
            time.sleep(30)
            continue
        if md5_of_file(temporary) == expected_md5:
            temporary.rename(destination)  # only a checked file gets the real name
            return "downloaded"
        print("  damaged download, trying again")
        time.sleep(30)
    raise RuntimeError("Could not download " + url)
