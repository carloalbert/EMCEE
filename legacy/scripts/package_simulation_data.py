#!/usr/bin/env python3
"""Consolidate local-only results, then create and verify a portable ZIP64 archive.

No simulation payload is discarded: consolidation renames files after recording
their hashes. Tracked results, code, caches, credentials and .git are excluded.
"""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

from audit_repository import digest, write_json
from simulation_paths import ROOT, simulation_root

MANIFEST = ROOT / "data/simulation_data_manifest.json"


def stream_hash(stream):
    result = hashlib.sha256()
    for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
        result.update(block)
    return result.hexdigest()


def discover(root):
    """Only untracked scientific-result locations; no broad home/.git traversal."""
    names = set()
    for flags in ([], ["--ignored"]):
        output = subprocess.check_output(
            ["git", "ls-files", "--others", "--exclude-standard", "-z", *flags], cwd=root
        )
        names.update(output.decode().split("\0"))
    result = []
    for name in sorted(names):
        path = Path(name)
        if not name or path.name == ".DS_Store" or "__pycache__" in path.parts:
            continue
        if path.suffix in (".pyc", ".cov"):
            continue
        if name != "Rplots.pdf" and path.parts[0] not in ("outputs", "data", "work", "scratch"):
            continue
        source = root / path
        if source.is_symlink() or not source.is_file():
            raise ValueError(f"Expected a regular simulation result: {source}")
        if name == "Rplots.pdf":
            target = Path("loose") / path
        elif path.parts[0] == "outputs":
            target = Path(*path.parts[1:])
        else:
            target = path
        result.append((name, target.as_posix()))
    return result


def migrate():
    destination = ROOT / "simulation_data"
    if MANIFEST.exists() or destination.exists():
        raise FileExistsError("Migration already started; inspect the manifest instead of repeating it.")
    entries = []
    seen = set()
    for old, new in discover(ROOT):
        if new in seen:
            raise ValueError(f"Destination collision: {new}")
        seen.add(new)
        source = ROOT / old
        entries.append({"original_path": old, "path": new,
                        "bytes": source.stat().st_size, "sha256": digest(source)})
    manifest = {"format_version": 1, "data_directory": "simulation_data",
                "source_git_commit": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], cwd=ROOT).decode().strip(),
                "files": entries}
    # Record the complete plan before any move, making interrupted moves auditable.
    write_json(MANIFEST, manifest)
    destination.mkdir()
    for entry in entries:
        source = ROOT / entry["original_path"]
        target = destination / entry["path"]
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            raise FileExistsError(target)
        source.rename(target)
        if digest(target) != entry["sha256"]:
            raise RuntimeError(f"Relocation checksum mismatch: {target}")
    write_json(destination / "MANIFEST.json", manifest)
    (destination / "TRANSFER.txt").write_text(
        "EMCEE local simulation data\n\n"
        "Extract the ZIP into a checkout of EMCEE containing the updated scripts.\n"
        "It creates simulation_data/ alongside src/, scripts/, data/ and outputs/.\n"
        "The Git-tracked code, author datasets and published summaries are NOT in this ZIP.\n"
        "Use the same updated repository revision on the other computer.\n\n"
        "Verify: python3 scripts/package_simulation_data.py verify\n"
        "Alternative location: set EMCEE_SIMULATION_DATA to the extracted simulation_data folder.\n"
        "MANIFEST.json records every original path, relative new path, byte count and SHA-256.\n"
        "Binary .bin traces are little-endian Float64, column-major (sweeps, replicas),\n"
        "as produced on this machine; accompanying metadata.csv specifies dimensions.\n"
        "See the repository's root README.md for mathematics and analysis commands.\n"
    )
    print(f"Relocated and verified {len(entries)} files ({sum(e['bytes'] for e in entries):,} bytes).", flush=True)


def verify(directory, manifest=None):
    manifest = manifest or json.loads((directory / "MANIFEST.json").read_text())
    for entry in manifest["files"]:
        relative = Path(entry["path"])
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Unsafe manifest path")
        path = directory / relative
        if path.stat().st_size != entry["bytes"] or digest(path) != entry["sha256"]:
            raise RuntimeError(f"Data checksum mismatch: {path}")
    print(f"Verified {len(manifest['files'])} data files.", flush=True)
    return manifest


def verify_zip(archive, manifest):
    expected = {"simulation_data/" + e["path"]: e for e in manifest["files"]}
    with zipfile.ZipFile(archive) as zipped:
        names = zipped.namelist()
        if len(names) != len(set(names)):
            raise ValueError("Duplicate archive entries")
        if set(names) != set(expected) | {"simulation_data/MANIFEST.json", "simulation_data/TRANSFER.txt"}:
            raise ValueError("Archive file list mismatch")
        if json.loads(zipped.read("simulation_data/MANIFEST.json")) != manifest:
            raise ValueError("Archive manifest mismatch")
        for index, (name, entry) in enumerate(expected.items(), 1):
            with zipped.open(name) as stream:
                checksum = stream_hash(stream)  # Reading to EOF also checks ZIP CRC.
            if zipped.getinfo(name).file_size != entry["bytes"] or checksum != entry["sha256"]:
                raise RuntimeError(f"Archive checksum mismatch: {name}")
            if index % 25 == 0:
                print(f"Verified ZIP payload {index}/{len(expected)}", flush=True)
        zipped.read("simulation_data/TRANSFER.txt")
    print("All ZIP payload SHA-256 and CRC checks passed.", flush=True)


def pack(archive):
    directory = simulation_root()
    manifest = verify(directory)
    files = {e["path"] for e in manifest["files"]} | {"MANIFEST.json", "TRANSFER.txt"}
    actual = {p.relative_to(directory).as_posix() for p in directory.rglob("*") if p.is_file()}
    if actual != files:
        raise ValueError("Data folder differs from manifest; update its inventory before packaging new runs.")
    partial = archive.with_suffix(archive.suffix + ".partial")
    checksum_path = archive.with_suffix(archive.suffix + ".sha256")
    if archive.exists() or partial.exists() or checksum_path.exists():
        raise FileExistsError("Refusing to overwrite an existing archive, partial archive or checksum.")
    archive.parent.mkdir(parents=True, exist_ok=True)
    total = sum(e["bytes"] for e in manifest["files"])
    if shutil.disk_usage(archive.parent).free < total + 100_000_000:
        raise RuntimeError("Insufficient space for a conservative uncompressed archive-size estimate")
    with zipfile.ZipFile(partial, "x", compression=zipfile.ZIP_DEFLATED,
                         compresslevel=1, allowZip64=True) as zipped:
        for index, name in enumerate(sorted(files), 1):
            zipped.write(directory / name, "simulation_data/" + name)
            if index % 10 == 0:
                print(f"Packed {index}/{len(files)} files", flush=True)
    verify_zip(partial, manifest)
    partial.rename(archive)
    checksum_path.write_text(f"{digest(archive)}  {archive.name}\n")
    print(f"Archive ready: {archive} ({archive.stat().st_size:,} bytes)", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("migrate")
    sub.add_parser("verify")
    cmd = sub.add_parser("pack")
    cmd.add_argument("--output", type=Path, default=ROOT / "transfers/EMCEE-simulation-data-2026-09-07.zip")
    args = parser.parse_args()
    if args.command == "migrate":
        migrate()
    elif args.command == "verify":
        verify(simulation_root())
    else:
        pack(args.output.resolve())


if __name__ == "__main__":
    main()
