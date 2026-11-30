#!/usr/bin/env python3
"""Download and install the optional DeepViscosity (MIT) model and weights.

The official Lailabcode/DeepViscosity repository is downloaded from GitHub,
checksum-verified, and installed into a gitignored external directory. A
separate conda environment is required for TensorFlow/Keras; see
tools/viscosity/environment.yml.

Usage:
    python3 tools/viscosity/setup_deepviscosity.py
    python3 tools/viscosity/setup_deepviscosity.py --create-env
"""

from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_DEST = os.path.join(ROOT, "tools", "viscosity", "external", "deepviscosity")
DEFAULT_COMMIT = "bf7a500da445b93c7f2546a3fa62062ac10e4fc0"
DEFAULT_URL = "https://codeload.github.com/Lailabcode/DeepViscosity/tar.gz/%s" % DEFAULT_COMMIT
DEFAULT_SHA256 = "6209f9e6dbf452d25c0bd799b70d304f94fbcb4d1f19a3cc5762116fca446dff"
ENV_FILE = os.path.join(ROOT, "tools", "viscosity", "environment.yml")
REQUIRED_FILES = ("deepviscosity_predictor.py", "LICENSE", "README.md")
REQUIRED_DIRS = ("DeepSP_CNN_model", "DeepViscosity_ANN_ensemble_models", "DeepViscosity_scaler")
COMMIT_FILE = "COMMIT"


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_commit(dest: str):
    path = os.path.join(dest, COMMIT_FILE)
    if not os.path.isfile(path):
        return None
    with open(path) as handle:
        return handle.read().strip() or None


def is_installed(dest: str) -> bool:
    return (all(os.path.isfile(os.path.join(dest, name)) for name in REQUIRED_FILES)
            and all(os.path.isdir(os.path.join(dest, name)) for name in REQUIRED_DIRS))


def download(url: str, target: str) -> None:
    with urllib.request.urlopen(url, timeout=900) as response:
        payload = response.read()
    if len(payload) < 1000000:
        raise RuntimeError("downloaded archive is too small (%d bytes)" % len(payload))
    with open(target, "wb") as handle:
        handle.write(payload)


def extract_archive(archive: str, dest: str) -> None:
    import tarfile
    with tempfile.TemporaryDirectory(prefix="deepviscosity_extract_") as tmp:
        with tarfile.open(archive, "r:gz") as bundle:
            bundle.extractall(tmp)
        candidates = [tmp]
        for entry in os.listdir(tmp):
            path = os.path.join(tmp, entry)
            if os.path.isdir(path) and os.path.isfile(os.path.join(path, "deepviscosity_predictor.py")):
                candidates = [path]
                break
        source = candidates[0]
        os.makedirs(dest, exist_ok=True)
        for entry in os.listdir(source):
            src = os.path.join(source, entry)
            dst = os.path.join(dest, entry)
            if os.path.isdir(src):
                shutil.copytree(src, dst, dirs_exist_ok=True)
            elif os.path.isfile(src):
                shutil.copy2(src, dst)


def create_env() -> int:
    if not os.path.isfile(ENV_FILE):
        print("Environment file missing: %s" % ENV_FILE, file=sys.stderr)
        return 1
    print("Creating/refreshing conda env 'deepviscosity' from %s ..." % ENV_FILE)
    result = subprocess.run(["conda", "env", "update", "--file", ENV_FILE, "--prune"])
    return result.returncode


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dest", default=DEFAULT_DEST, help="installation directory")
    parser.add_argument("--url", default=DEFAULT_URL, help="official tarball URL")
    parser.add_argument("--sha256", default=DEFAULT_SHA256, help="expected tarball SHA-256")
    parser.add_argument("--commit", default=DEFAULT_COMMIT, help="upstream commit to record")
    parser.add_argument("--force", action="store_true", help="reinstall even if present")
    parser.add_argument("--create-env", action="store_true", help="also create/update conda env")
    args = parser.parse_args()

    if is_installed(args.dest) and not args.force and read_commit(args.dest) == args.commit:
        print("DeepViscosity already installed at pinned commit: %s" % args.dest)
    else:
        if is_installed(args.dest) and not args.force:
            print("DeepViscosity installed at commit %s; pinned commit is %s; reinstalling" % (read_commit(args.dest) or "unknown", args.commit))
        parent = os.path.dirname(os.path.abspath(args.dest))
        try:
            os.makedirs(parent, exist_ok=True)
        except OSError as exc:
            print("Cannot create parent directory %s: %s" % (parent, exc), file=sys.stderr)
            return 1
        with tempfile.TemporaryDirectory(prefix="deepviscosity_download_") as tmp:
            archive = os.path.join(tmp, "DeepViscosity.tar.gz")
            print("Downloading DeepViscosity tarball from %s ..." % args.url)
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
            shutil.copy2(archive, os.path.join(args.dest, "DeepViscosity.tar.gz"))
            with open(os.path.join(args.dest, COMMIT_FILE), "w") as handle:
                handle.write(args.commit + "\n")
        if not is_installed(args.dest):
            print("Installation incomplete at %s" % args.dest, file=sys.stderr)
            return 1
        print("DeepViscosity installed: %s" % args.dest)

    if args.create_env:
        return create_env()
    print("Next: conda env update --file tools/viscosity/environment.yml --prune")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
