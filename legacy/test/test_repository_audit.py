"""Preservation utility regression tests; no real result directories are changed."""

import importlib.util
from pathlib import Path
import tempfile
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

SPEC = importlib.util.spec_from_file_location(
    "audit_repository", Path(__file__).resolve().parents[1] / "scripts/audit_repository.py"
)
audit = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(audit)


class PreservationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name).resolve()
        self.root = self.base / "repo"
        for name in audit.PROTECTED:
            (self.root / name).mkdir(parents=True)
        self.root_patch = patch.object(audit, "ROOT", self.root)
        self.root_patch.start()
        self.addCleanup(self.root_patch.stop)

    def test_snapshot_verification_detects_changes_and_missing_files(self):
        result = self.root / "data/result.txt"
        result.write_text("original")
        snapshot = audit.records()
        audit.verify(snapshot)
        result.write_text("modified")
        with self.assertRaisesRegex(RuntimeError, "Changed"):
            audit.verify(snapshot)
        result.unlink()
        with self.assertRaisesRegex(RuntimeError, "Missing"):
            audit.verify(snapshot)

    def test_import_retains_source_and_refuses_overwrite(self):
        source = self.base / "source"
        source.mkdir()
        (source / "trace.bin").write_bytes(b"original trace")
        destination = self.root / "simulation_data/archive/import"
        report = self.root / "outputs/import.json"
        audit.import_tree(source, destination, report)
        audit.import_tree(source, destination, report)  # Identical imports are safe.
        self.assertEqual((source / "trace.bin").read_bytes(), b"original trace")
        self.assertEqual((destination / "trace.bin").read_bytes(), b"original trace")
        (source / "trace.bin").write_bytes(b"different trace")
        with self.assertRaises(FileExistsError):
            audit.import_tree(source, destination, report)
        self.assertEqual((destination / "trace.bin").read_bytes(), b"original trace")

    def test_inventory_scope_excludes_self_referential_reports(self):
        for name in audit.REPORTS:
            (self.root / name).write_text("report")
        (self.root / "Rplots.pdf").write_bytes(b"loose plot")
        self.assertEqual(set(audit.records()), {"Rplots.pdf"})

    def test_import_rejects_outside_destination_and_symlinks(self):
        source = self.base / "source"
        source.mkdir()
        report = self.root / "outputs/import.json"
        with self.assertRaises(ValueError):
            audit.import_tree(source, self.base / "outside", report)
        (source / "linked").symlink_to(report)
        with self.assertRaisesRegex(ValueError, "symlink"):
            audit.import_tree(source, self.root / "simulation_data/archive/import", report)


if __name__ == "__main__":
    unittest.main()
