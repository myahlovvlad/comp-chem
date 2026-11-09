import csv
import json
import math
from pathlib import Path
import tempfile
import unittest

class Photophysics(unittest.TestCase):
    def test_network_source_is_provenance_text(self):
        from comp_chem.native import run_request
        data=json.loads(Path('examples/platform/jablonski-network.json').read_text())
        result=run_request({'schema':'comp-chem.request.v1','request_id':'photo','task':{'operation':'photophysics.network','input':data}})
        self.assertEqual(result['status'],'ok');self.assertEqual(result['provenance']['input_files'],[])

    def test_two_state_decay_and_conservation(self):
        from comp_chem.photophysics import network
        states=[{'id':'S0','energy_ev':0,'multiplicity':1},{'id':'S1','energy_ev':2,'multiplicity':1}]
        transitions=[{'from':'S1','to':'S0','process':'fluorescence','rate_s_inverse':2,'rate_source':'analytic test'}]
        result=network(states,transitions,source='analytic test',simulation={'initial_populations':{'S0':0,'S1':1},'times_s':[0,.5,1],'closed_network_confirmed':True})
        for t,p in zip(result['simulation']['times_s'],result['simulation']['populations']):
            self.assertAlmostEqual(p[1],math.exp(-2*t),places=12);self.assertAlmostEqual(sum(p),1,places=12)
        transitions[0].pop('rate_s_inverse')
        with self.assertRaisesRegex(ValueError,'unknown rates'):network(states,transitions,source='test',simulation={'closed_network_confirmed':True})
        transitions[0]['process']='phosphorescence'
        with self.assertRaisesRegex(ValueError,'spin mismatch'):network(states,transitions,source='test')

class QsarIntegrity(unittest.TestCase):
    def test_scaffold_separation_and_grouped_cv(self):
        import numpy as np
        from comp_chem.qsar import _split
        groups=[f'g{i//5}' for i in range(150)];y=np.asarray([i%2 for i in range(150)])
        for task in ['regression','classification']:
            parts=_split(y,groups,task,42)
            for a,b in [('train','calibration'),('train','test'),('calibration','test')]:self.assertFalse({groups[i] for i in parts[a]} & {groups[i] for i in parts[b]})

    def test_explicit_curation_and_conflicting_labels(self):
        from comp_chem.datasets import prepare
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);raw=root/'input.csv';raw.write_text('smiles,target\nCCO,0\nCCO,1\nCCN,0\nCC.[Na+],1\n')
            with self.assertRaises(ValueError):prepare(raw,root/'rejected.csv')
            report=prepare(raw,root/'clean.csv',exclude_invalid=True,exclude_conflicting_labels=True)
            self.assertEqual(report['kept'],1);self.assertEqual(len(report['excluded']),3)
            with (root/'clean.csv').open(encoding='utf-8') as stream:self.assertEqual(list(csv.DictReader(stream))[0]['smiles'],'CCN')

    def test_no_arbitrary_serialized_type_trust(self):
        from comp_chem.qsar import _load,_json,_hash
        import skops.io as sio
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            for name in ['model.skops','model-card.json','splits.json','test-predictions.json']:(root/name).write_text('{}')
            _json(root/'manifest.json',{'schema':'comp-chem.qsar-artifact.v1','files':{n:_hash(root/n) for n in ['model.skops','model-card.json','splits.json','test-predictions.json']}})
            (root/'model.skops').write_text('tampered')
            with self.assertRaisesRegex(ValueError,'checksum'):_load(root)

class ElectronicBoundary(unittest.TestCase):
    def test_native_fields_and_viewer_rejects_bad_unit(self):
        from comp_chem.native import run_request
        from comp_chem.electronic_viewer import read_electronic
        from comp_chem.visualization import render
        calculation={'atoms':[{'atomic_number':1,'position':[0,0,0]},{'atomic_number':1,'position':[0,0,1.4]}],'coordinate_unit':'bohr','charge':0,'multiplicity':1,'provider':'hartree','method':'rhf','basis':'sto-3g'}
        request={'schema':'comp-chem.request.v1','request_id':'density','task':{'operation':'qm.electronic_structure','input':{'calculation':calculation,'spacing_bohr':.5,'padding_bohr':5,'excited_roots':1}}}
        response=run_request(request)
        if response['status']=='unavailable':self.skipTest('Hartree not compiled')
        self.assertEqual(response['status'],'ok');self.assertAlmostEqual(response['result']['sampled_electron_count'],2,delta=.003)
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'fields.json';path.write_text(json.dumps(response),encoding='utf-8')
            report=render(Path(folder)/'viewer.html',electronic_file=str(path))
            self.assertFalse(report['external_network_required']);self.assertIn('state_diagram',report)
            response['result']['density']['unit']='e/angstrom^3';path.write_text(json.dumps(response))
            with self.assertRaisesRegex(ValueError,'units'):read_electronic(path)

if __name__=='__main__':unittest.main()
