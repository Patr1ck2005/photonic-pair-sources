"""Reproduce both papers' checks with Python's standard library only."""

import argparse
import gc
from hashlib import sha256
from pathlib import Path
import runpy
import sys

BASE = Path(__file__).resolve().parent


def integrity():
    manifest = BASE / "MANIFEST.sha256"
    seen = set()
    for row in manifest.read_text(encoding="ascii").splitlines():
        expected, name = row.split("  ", 1)
        f = (BASE / name).resolve()
        if not f.is_relative_to(BASE) or f in seen:
            raise ValueError("Invalid path in the manifest")
        if sha256(f.read_bytes()).hexdigest() != expected:
            raise ValueError("Digest mismatch: " + name)
        seen.add(f)
    if not seen:
        raise ValueError("Empty manifest")
    print(len(seen), "files match MANIFEST.sha256")


def run(title, files):
    print("\n" + title, flush=True)
    for name in files:
        print("\n[checks/" + name + ".py]", flush=True)
        runpy.run_path(str(BASE / "checks" / (name + ".py")), run_name="__main__")
        gc.collect()


def main():
    if sys.version_info < (3, 9) or not __debug__:
        raise SystemExit("Use Python 3.9 or newer without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", choices=("w-state", "capacity"), help="run only one paper")
    parser.add_argument(
        "--hashes",
        action="store_true",
        help="also compare the release files to MANIFEST.sha256",
    )
    args = parser.parse_args()
    if args.hashes:
        integrity()
    if args.paper != "capacity":
        run("A. Exact W rates | algebra and hand-proof constants", ["identities", "constants"])
        run(
            "A. Exact W rates | polynomial certificates",
            ["six/verify", "six/replay", "eight/verify", "eight/replay", "ten/compact"],
        )
        run("A. Exact W rates | interval proofs", ["finite", "finite_replay"])
    if args.paper != "w-state":
        run(
            "B. Preparation | supporting examples only, not needed by the proofs",
            ["capacity", "qubits"],
        )
    print("\nAll requested checks passed.")


if __name__ == "__main__":
    main()
