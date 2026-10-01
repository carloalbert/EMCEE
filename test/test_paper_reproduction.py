import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from reproduce_paper import check_run, selected_runs, simulation_command

class PaperWorkflowTests(unittest.TestCase):
    def test_selection_contains_exact_paper_settings(self):
        entries=selected_runs()
        self.assertEqual(len(entries),84)
        self.assertEqual(sum(int(e['config']['nrep']) for e in entries),5632)
        gaussian=[e for e in entries if e['target']=='gaussian']
        self.assertEqual(len(gaussian),78)
        self.assertEqual(len({(e['config']['move'],e['config']['d'],e['config']['L']) for e in gaussian}),78)
        for e in gaussian:
            c=e['config']
            if c['move']=='SM' and c['d']=='10' and c['L'] in ('60','110'):
                self.assertEqual(c['nrep'],'128');self.assertEqual(c['nsweeps'],'131072')
                self.assertIn('validation',e['path'])
        self.assertTrue(all(e['config']['sigma']=='0.1' for e in entries if e['target']=='rosenbrock'))

    def test_simulation_command_retains_original_seed(self):
        for e in selected_runs():
            cmd=simulation_command(e,Path('/tmp/new-run'),3)
            self.assertEqual(cmd[-2],e['config']['seed'])
            self.assertIn('--threads=3',cmd)

    def test_completed_marker_does_not_hide_wrong_or_truncated_data(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);run=root/'case';run.mkdir()
            c={'d':'2','nsweeps':'3','nrep':'2'}
            e={'path':'case','target':'gaussian','config':c}
            (run/'COMPLETE').touch()
            (run/'config.txt').write_text('d=2\nnsweeps=3\nnrep=2\n')
            for i in (1,2):(run/f'rep_{i:04d}.bin').write_bytes(bytes(24))
            check_run(e,root)
            (run/'rep_0002.bin').write_bytes(bytes(20))
            with self.assertRaisesRegex(RuntimeError,'size'):check_run(e,root)
            (run/'config.txt').write_text('d=4\nnsweeps=3\nnrep=2\n')
            with self.assertRaisesRegex(RuntimeError,'Configuration'):check_run(e,root)
