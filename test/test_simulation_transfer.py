"""Portable-path and ZIP integrity checks using small isolated fixtures."""

import json
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from audit_repository import digest
from package_simulation_data import verify, verify_zip
from simulation_paths import simulation_input


class TransferTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name).resolve() / "checkout"
        self.data = self.root.parent / "external-data"
        self.root.mkdir()
        self.data.mkdir()

    def make_file(self, name):
        path = self.data / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"simulation payload")
        return path

    def test_relocated_input_wins_over_old_directory(self):
        old = self.root / "outputs/small_jump_d5_l7/de_traces"
        old.mkdir(parents=True)
        target = self.make_file("small_jump_d5_l7/de_traces/trace.csv")
        result = simulation_input(old, root=self.root, data_root=self.data)
        self.assertEqual(result, target.parent)

    def test_old_work_and_temporary_aliases(self):
        cases = [
            (self.root / "work/de_dynamic_traces/trace.csv", "archive/de_dynamic_traces/trace.csv"),
            (self.root / "work/hard_edge_speed4/summary.csv", "archive/dynamic_hard_edge_runs/hard_edge_speed4/summary.csv"),
            (Path("/tmp/sm_delta0p2_d10/metadata.csv"), "archive/rescued_2026-09-07/sm_delta0p2_d10/metadata.csv"),
            (Path("/private/tmp/sm_delta0p2_d10/metadata.csv"), "archive/rescued_2026-09-07/sm_delta0p2_d10/metadata.csv"),
        ]
        for old, relative in cases:
            target = self.make_file(relative)
            self.assertEqual(simulation_input(old, root=self.root, data_root=self.data), target)

    def test_external_data_rebases_current_paths(self):
        target = self.make_file("example/trace.bin")
        self.assertEqual(simulation_input(self.root / "simulation_data/example/trace.bin",
                                         root=self.root, data_root=self.data), target)

    def test_missing_input_has_restore_instructions(self):
        with self.assertRaisesRegex(FileNotFoundError, "Extract"):
            simulation_input(self.root / "outputs/missing.bin", root=self.root, data_root=self.data)

    def test_zip_validates_exact_payload_and_rejects_bad_hash(self):
        payload = self.make_file("example/trace.bin")
        entry = {"path": "example/trace.bin", "bytes": payload.stat().st_size, "sha256": digest(payload)}
        manifest = {"files": [entry]}
        archive = self.root.parent / "fixture.zip"
        with zipfile.ZipFile(archive, "w", allowZip64=True) as zipped:
            zipped.write(payload, "simulation_data/example/trace.bin")
            zipped.writestr("simulation_data/MANIFEST.json", json.dumps(manifest))
            zipped.writestr("simulation_data/TRANSFER.txt", "instructions")
        verify(self.data, manifest)
        verify_zip(archive, manifest)
        payload.write_bytes(b"changed")
        with self.assertRaisesRegex(RuntimeError, "checksum mismatch"):
            verify(self.data, manifest)
        bad_archive = self.root.parent / "corrupt-payload.zip"
        with zipfile.ZipFile(bad_archive, "w") as zipped:
            zipped.write(payload, "simulation_data/example/trace.bin")
            zipped.writestr("simulation_data/MANIFEST.json", json.dumps(manifest))
            zipped.writestr("simulation_data/TRANSFER.txt", "instructions")
        with self.assertRaisesRegex(RuntimeError, "checksum mismatch"):
            verify_zip(bad_archive, manifest)


if __name__ == "__main__":
    unittest.main()
