"""Repeat actual native requests; dataset-independent unit tests remain separate."""
import unittest,json,os
from pathlib import Path
from benchmarks.verify_physics import ROOT,reproduce,select

class NativeReproducibility(unittest.TestCase):
    def test_twenty_real_complexes_have_identical_native_poses(self):
        run=ROOT/'benchmarks/results/run_v1';manifest=run/'manifest.json'
        if not manifest.is_file():self.skipTest('Frozen native benchmark manifest is required')
        snapshot=json.loads(manifest.read_text(encoding='utf-8'))['engine_snapshot']
        engine=ROOT/Path(snapshot.replace('\\','/'))
        if not run.is_dir() or not engine.exists():self.skipTest('Full native benchmark artifacts are required')
        try:select(run)
        except ValueError:self.skipTest('Fewer than twenty computed native cases yet')
        result=reproduce(run,engine,workers=2)
        self.assertEqual(result['count'],20)
        self.assertTrue(all(r['exact_float_and_coordinate_equality'] for r in result['cases']))
if __name__=='__main__':unittest.main()
