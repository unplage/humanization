#!/usr/bin/env python3
"""Download and install the optional Protein-Sol (GPLv3) local predictor.

The official University of Manchester Perl package is downloaded from its
software page, checksum-verified, and installed into a gitignored external
directory. No GPLv3 source or reference data is committed to this MIT repo.

Usage:
    python3 tools/developability/setup_protein_sol.py
    python3 tools/developability/setup_protein_sol.py --force
"""

from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import sys
import tempfile
import urllib.request
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_DEST = os.path.join(ROOT, "tools", "developability", "external", "protein_sol")
DEFAULT_URL = "https://protein-sol.manchester.ac.uk/cgi-bin/utilities/download_sequence_code.php"
DEFAULT_SHA256 = "4df32c61fca53adcb2394a528babd1ad85cb5c551bf7bd1c56d134097fb2b1b8"
WRAPPER = "multiple_prediction_wrapper_export.sh"
REQUIRED = (
    WRAPPER,
    "fasta_seq_reformat_export.pl",
    "seq_compositions_perc_pipeline_export.pl",
    "server_prediction_seq_export.pl",
    "seq_props_ALL_export.pl",
    "profiles_gather_export.pl",
    "seq_reference_data.txt",
    "ss_propensities.txt",
)


def is_installed(dest: str) -> bool:
    return all(os.path.isfile(os.path.join(dest, name)) for name in REQUIRED)


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, target: str) -> None:
    with urllib.request.urlopen(url, timeout=120) as response:
        payload = response.read()
    if len(payload) < 1000:
        raise RuntimeError("downloaded file is too small to be the Protein-Sol archive")
    with open(target, "wb") as handle:
        handle.write(payload)


def extract_archive(zip_path: str, dest: str) -> None:
    with tempfile.TemporaryDirectory(prefix="protein_sol_extract_") as tmp:
        with zipfile.ZipFile(zip_path) as archive:
            archive.extractall(tmp)
        candidates = [tmp]
        for entry in os.listdir(tmp):
            path = os.path.join(tmp, entry)
            if os.path.isdir(path) and os.path.isfile(os.path.join(path, WRAPPER)):
                candidates = [path]
                break
        source = candidates[0]
        os.makedirs(dest, exist_ok=True)
        for name in os.listdir(source):
            path = os.path.join(source, name)
            if os.path.isfile(path):
                shutil.copy2(path, os.path.join(dest, name))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dest", default=DEFAULT_DEST, help="installation directory")
    parser.add_argument("--url", default=DEFAULT_URL, help="official archive URL")
    parser.add_argument("--sha256", default=DEFAULT_SHA256, help="expected archive SHA-256")
    parser.add_argument("--force", action="store_true", help="reinstall even if already present")
    args = parser.parse_args()

    if is_installed(args.dest) and not args.force:
        print("Protein-Sol already installed: %s" % args.dest)
        return 0

    parent = os.path.dirname(os.path.abspath(args.dest))
    try:
        os.makedirs(parent, exist_ok=True)
    except OSError as exc:
        print("Cannot create parent directory %s: %s" % (parent, exc), file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory(prefix="protein_sol_download_") as tmp:
        archive = os.path.join(tmp, "protein_sol_sequence.zip")
        print("Downloading Protein-Sol archive from %s ..." % args.url)
        try:
            download(args.url, archive)
        except Exception as exc:
            print("Download failed: %s" % exc, file=sys.stderr)
            return 1
        actual = sha256_file(archive)
        if actual != args.sha256:
            print("SHA-256 mismatch: expected %s, got %s" % (args.sha256, actual), file=sys.stderr)
            return 1
        print("SHA-256 verified: %s" % actual)
        try:
            extract_archive(archive, args.dest)
        except Exception as exc:
            print("Extraction failed: %s" % exc, file=sys.stderr)
            return 1
        shutil.copy2(archive, os.path.join(args.dest, "protein_sol_sequence.zip"))

    missing = [name for name in REQUIRED if not os.path.isfile(os.path.join(args.dest, name))]
    if missing:
        print("Installation incomplete; missing: %s" % ", ".join(missing), file=sys.stderr)
        return 1
    print("Protein-Sol installed: %s" % args.dest)
    print("NOTE: the official package is GNU GPL v3; it is kept outside version control.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
