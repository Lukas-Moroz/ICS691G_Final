"""
download_tools.py — Small helpers for downloading files safely. Used by scripts 01, 03 and 05.

WHAT IS IN HERE
    download_text()  download a small web page or table and return it as text
    download_file()  download a big file to disk, show progress, and check that the
                     copy is complete (right size, right MD5 fingerprint)
    md5_of_file()    compute a file's MD5 fingerprint
    log_download()   add a line to a log file saying what was downloaded and when

WHAT IS AN MD5 FINGERPRINT?
    MD5 turns a whole file into a 32-character code. If even one byte of the file
    changes, the code changes. Data archives publish the code for each file. If our
    copy gives the same code, the download is complete and undamaged.

WHY CERTIFI?
    A program checks a website's security certificate before trusting it, using a list
    of trusted certificate authorities. Python installed from python.org on a Mac does
    not come with that list switched on, so HTTPS downloads fail with
    "CERTIFICATE_VERIFY_FAILED". The small `certifi` package supplies the list, so we
    hand it to every download. That way the scripts work the same on a Mac and on Koa.
"""

import hashlib
import ssl
import time
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path

import certifi

# Read big files in pieces of 1 MB, so we never hold a whole 1 GB file in memory.
CHUNK_SIZE = 1024 * 1024

# The list of trusted certificate authorities, made once and reused for every download.
SECURE_CONNECTION_SETTINGS = ssl.create_default_context(cafile=certifi.where())


def open_url(url, form_fields=None):
    """
    Open a web address and return the response (call .read() on it to get the data).

    Input:  url          the address
            form_fields  optional dictionary to send as a POST request (NCBI wants long
                         ID lists sent this way); None means a normal GET request
    """
    if form_fields is None:
        request = urllib.request.Request(url)
    else:
        encoded_fields = urllib.parse.urlencode(form_fields).encode("utf-8")
        request = urllib.request.Request(url, data=encoded_fields)
    return urllib.request.urlopen(request, timeout=300, context=SECURE_CONNECTION_SETTINGS)


def download_text(url, form_fields=None, attempts=3):
    """
    Download a web page or a small file and return it as text.

    Input:  url, optional form_fields (see open_url), and how many times to try
    Output: the downloaded text
    Why the retries: big public servers sometimes drop a request, and trying again
    after a short wait usually works.
    """
    for attempt_number in range(1, attempts + 1):
        try:
            with open_url(url, form_fields) as response:
                return response.read().decode("utf-8")
        except OSError as error:
            print("    attempt " + str(attempt_number) + " of " + str(attempts) + " failed: " + str(error))
            if attempt_number == attempts:
                raise
            time.sleep(5)


def md5_of_file(path):
    """Return the MD5 fingerprint of a file as 32 hexadecimal characters."""
    fingerprint = hashlib.md5()
    with open(path, "rb") as file:
        while True:
            chunk = file.read(CHUNK_SIZE)
            if not chunk:
                break
            fingerprint.update(chunk)
    return fingerprint.hexdigest()


def file_is_already_complete(path, expected_bytes, expected_md5):
    """
    Check whether a file we downloaded earlier is complete, so it can be skipped.

    Output: True only if the file exists AND its size and MD5 match what we expect.
            (A check that was not given, i.e. None, is not tested.)
    """
    if not path.exists():
        return False
    if expected_bytes is not None and path.stat().st_size != expected_bytes:
        return False
    if expected_md5 is not None and md5_of_file(path) != expected_md5:
        return False
    return True


def copy_response_to_file(response, temporary_path, label):
    """
    Save a download to disk piece by piece, printing progress about every 50 MB.

    Output: the number of bytes written
    """
    bytes_written = 0
    next_progress_report = 50 * CHUNK_SIZE
    with open(temporary_path, "wb") as output_file:
        while True:
            chunk = response.read(CHUNK_SIZE)
            if not chunk:
                break
            output_file.write(chunk)
            bytes_written = bytes_written + len(chunk)
            if bytes_written >= next_progress_report:
                print("    " + label + ": " + str(bytes_written // CHUNK_SIZE) + " MB so far...")
                next_progress_report = next_progress_report + 50 * CHUNK_SIZE
    return bytes_written


def download_file(url, destination, expected_bytes=None, expected_md5=None, attempts=3):
    """
    Download a (possibly big) file to disk and check it.

    Input:  url            where to download from
            destination    where to save it (a Path)
            expected_bytes the size the file should have, or None to skip this check
            expected_md5   the MD5 fingerprint it should have, or None to skip this check
    Output: "skipped" if a complete copy was already there, otherwise "downloaded"

    How it stays safe:
      * The data goes into "<name>.part" first and is renamed only when it passes the
        checks, so a half-finished download never looks finished.
      * If a complete copy already exists, nothing is downloaded. This makes it safe to
        re-run a script after an interruption.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    if file_is_already_complete(destination, expected_bytes, expected_md5):
        return "skipped"

    temporary_path = destination.with_name(destination.name + ".part")
    for attempt_number in range(1, attempts + 1):
        try:
            with open_url(url) as response:
                bytes_written = copy_response_to_file(response, temporary_path, destination.name)
        except OSError as error:
            print("    attempt " + str(attempt_number) + " of " + str(attempts) + " failed: " + str(error))
            if attempt_number == attempts:
                raise
            time.sleep(5)
            continue

        # Check the copy before accepting it.
        if expected_bytes is not None and bytes_written != expected_bytes:
            print("    wrong size: got " + str(bytes_written) + " bytes, expected " + str(expected_bytes))
            continue
        if expected_md5 is not None and md5_of_file(temporary_path) != expected_md5:
            print("    wrong MD5 fingerprint; the file is damaged, trying again")
            continue

        temporary_path.rename(destination)
        return "downloaded"

    raise RuntimeError("Could not download a complete copy of " + url)


def log_download(log_file, description, url, saved_file):
    """
    Add one line to a download log: date and time, description, URL, file, size.

    Why: months from now, the log tells you exactly which version of each file was
    used and when it was downloaded.
    """
    log_file.parent.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    size_in_bytes = Path(saved_file).stat().st_size
    line = (timestamp + "\t" + description + "\t" + url + "\t"
            + str(saved_file) + "\t" + str(size_in_bytes) + " bytes\n")
    with open(log_file, "a") as log:
        log.write(line)
