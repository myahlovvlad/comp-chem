"""Regression checks for baseline preservation and explicit failure accounting."""
from pathlib import Path
import hashlib,json,unittest
from benchmarks.datasets import ROOT
from benchmarks.diagnose import stage,unsupported

class IterationEvidence(unittest.TestCase):
    def test_frozen_baseline_checksums_are_unchanged(self):
        out=ROOT/'benchmarks/results/baseline_v0'
        if not (out/'manifest.json').exists():self.skipTest('Baseline snapshot not distributed in this checkout')
        manifest=json.loads((out/'manifest.json').read_text(encoding='utf-8'))
        for file,expected in manifest['files'].items():self.assertEqual(hashlib.sha256((out/file).read_bytes()).hexdigest(),expected,file)
        self.assertEqual(hashlib.sha256((out/'source.zip').read_bytes()).hexdigest(),manifest['source_archive_sha256'])
        for file in ['posebusters/posebusters_results.csv','casf2016/casf2016_results.csv','dudez/dudez_metrics.csv']:self.assertEqual((out/file).read_bytes(),(out/Path(file).name).read_bytes())

    def test_chemical_parameter_failure_and_structure_parse_failure_remain_distinct(self):
        missing={'stage':'uff_param','reason':'uff_missing_param','element_or_type':'O:degree=1:charge=-1','error_detail':'UFF: unsupported atom Element(O) degree=1, charge=-1'}
        malformed={'stage':'receptor_types','reason':'Receptor chemistry/sanitization failed: Explicit valence C, 5'}
        self.assertEqual(stage(missing),'uff_param');self.assertEqual(unsupported(missing),['O:degree=1:charge=-1']);self.assertEqual(stage(malformed),'parse')
        registry=json.loads((ROOT/'docs/force-field-registry.json').read_text(encoding='utf-8'));native=next(r for r in registry['fields'] if r['id']=='native-uff');self.assertEqual(len(native['coverage_v1']),10)
        scenarios=json.loads((ROOT/'docs/user-scenarios.json').read_text(encoding='utf-8'));self.assertEqual(sum(r['status']=='executable' for r in scenarios['scenarios']),24)
        status={r['id']:r['status'] for r in scenarios['scenarios']}
        for identifier in ['qm.dft','descriptor.admet','visualize.structures-spectra']:self.assertEqual(status[identifier],'executable')
        self.assertEqual(status['spectra.predict'],'needs_implementation')
if __name__=='__main__':unittest.main()
