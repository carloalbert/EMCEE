#!/usr/bin/env python3
"""Lossless result inventory and explicit, non-overwriting archival imports.

Standard library only. This maintenance utility never deletes source files.
See README.md for the September 2026 preservation audit and backup limitations.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from simulation_paths import simulation_input, simulation_root

ROOT = Path(__file__).resolve().parents[1]
PROTECTED = ("data", "outputs", "reference", "simulation_data", "legacy")
LOOSE_RESULTS = ("Rplots.pdf",)
REPORTS = {"outputs/repository_inventory.csv", "outputs/housekeeping_preservation.json", "outputs/consolidation_verification.json"}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def records():
    result = {}
    for name in LOOSE_RESULTS:
        path = ROOT / name
        if path.is_file():
            result[name] = {"bytes": path.stat().st_size, "sha256": digest(path)}
    for directory in PROTECTED:
        for path in sorted((ROOT / directory).rglob("*")):
            relative = path.relative_to(ROOT).as_posix()
            if path.is_file() and relative not in REPORTS and path.name != ".DS_Store" and "__pycache__" not in path.parts and path.suffix != ".pyc":
                result[relative] = {"bytes": path.stat().st_size, "sha256": digest(path)}
    return result


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def verify(snapshot):
    for relative, expected in snapshot.items():
        if Path(relative).name == ".DS_Store": continue  # Finder metadata is not research data.
        path = ROOT / relative
        ledger = ROOT / "data/consolidation_moves.json"
        if ledger.exists():
            mapping = json.loads(ledger.read_text()).get("paths", {})
            for old, new in sorted(mapping.items(), key=lambda item: -len(item[0])):
                try: suffix = Path(relative).relative_to(old)
                except ValueError: continue
                path = ROOT / new / suffix
                break
        if not path.is_file():
            try:
                path = simulation_input(ROOT / relative, root=ROOT, data_root=simulation_root())
            except FileNotFoundError:
                raise RuntimeError(f"Missing preserved result: {relative}") from None
        if path.stat().st_size != expected["bytes"] or digest(path) != expected["sha256"]:
            raise RuntimeError(f"Changed preserved result: {relative}")
    print(f"Verified {sum(Path(p).name != chr(46)+'DS_Store' for p in snapshot)} result files byte-for-byte (Finder metadata excluded).")


def import_tree(source, destination, report):
    source = source.resolve(strict=True)
    destination = destination.resolve()
    destination.relative_to(ROOT / "simulation_data")  # Local-only data has one home.
    if source == destination or source in destination.parents:
        raise ValueError("Source and destination trees must be separate")
    entries = []
    for path in sorted(source.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"Refusing a symlink import: {path}")
        if not path.is_file():
            continue
        target = destination / path.relative_to(source)
        expected = digest(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            if digest(target) != expected:
                raise FileExistsError(f"Refusing to overwrite: {target}")
        else:
            shutil.copy2(path, target)
        if digest(target) != expected:
            raise RuntimeError(f"Copy verification failed: {target}")
        entries.append({"source": str(path), "destination": str(target.relative_to(ROOT)),
                        "bytes": path.stat().st_size, "sha256": expected})
    write_json(report, entries)
    print(f"Copied/verified {len(entries)} files from {source}; sources retained.")


def inventory(destination):
    tracked = set(subprocess.check_output(
        ["git", "ls-files", "-z"], cwd=ROOT).decode().split("\0"))
    ignored = set(subprocess.check_output(
        ["git", "ls-files", "--others", "--ignored", "--exclude-standard", "-z"],
        cwd=ROOT).decode().split("\0"))
    snapshot = records()
    with destination.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["path", "bytes", "sha256", "git_status_at_audit"])
        for path, item in snapshot.items():
            status = "tracked" if path in tracked else "ignored-local-only" if path in ignored else "untracked"
            writer.writerow([path, item["bytes"], item["sha256"], status])
    print(f"Inventoried {len(snapshot)} result files ({sum(v['bytes'] for v in snapshot.values()):,} bytes).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("snapshot", "verify"):
        commands.add_parser(command).add_argument("manifest", type=Path)
    imp = commands.add_parser("import-tree")
    imp.add_argument("source", type=Path)
    imp.add_argument("destination", type=Path)
    imp.add_argument("--report", type=Path, required=True)
    inv = commands.add_parser("inventory")
    inv.add_argument("destination", type=Path)
    args = parser.parse_args()
    if args.command == "snapshot":
        if args.manifest.exists():
            raise FileExistsError(args.manifest)
        snapshot = records()
        write_json(args.manifest, snapshot)
        print(f"Snapshotted {len(snapshot)} result files.")
    elif args.command == "verify":
        verify(json.loads(args.manifest.read_text()))
    elif args.command == "import-tree":
        import_tree(args.source, args.destination, args.report)
    else:
        inventory(args.destination)


if __name__ == "__main__":
    main()
