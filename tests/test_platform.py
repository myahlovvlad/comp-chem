import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from comp_chem.contracts import validate_response
from comp_chem.native import engine_path,run_request

class NativeBoundary(unittest.TestCase):
    def test_generated_schemas_match_checked_in_files(self):
        from jsonschema import Draft202012Validator
        schemas=json.loads(subprocess.check_output([str(engine_path()),'schema']))
        for name,schema in schemas.items():
            self.assertEqual(schema,json.loads(Path(f'schemas/{name}-v1.schema.json').read_text(encoding='utf-8')))
            Draft202012Validator.check_schema(schema)
        request={'schema':'comp-chem.request.v1','request_id':'typed','task':{'operation':'descriptors.catalog'}}
        Draft202012Validator(schemas['request']).validate(request)
        response=run_request(request)
        Draft202012Validator(schemas['response']).validate(response)
        broken=dict(response,status='error')
        self.assertFalse(Draft202012Validator(schemas['response']).is_valid(broken))
        with self.assertRaises(ValueError):validate_response(broken)

    def test_partial_batch_preserves_ids_and_invalid_units_fail(self):
        request={'schema':'comp-chem.request.v1','request_id':'batch','task':{'operation':'descriptors.compute','input':{'records':[{'id':'a','smiles':'CCO'},{'id':'b','smiles':'('}],'descriptors':['molecular_weight']}}}
        result=run_request(request)
        self.assertEqual(result['status'],'partial')
        self.assertEqual([r['id'] for r in result['result']['records']],['a','b'])
        request['schema']='unknown'
        with self.assertRaises(ValueError):run_request(request)
        with self.assertRaises(ValueError):run_request({'schema':'comp-chem.request.v1','request_id':'a','task':{'operation':'qm.single_point','input':{'coordinate_unit':'nanometers'}}})

    def test_nonconvergence_is_not_a_success(self):
        q={'atoms':[{'atomic_number':1,'position':[0,0,0]},{'atomic_number':1,'position':[0,0,1.4]}],'coordinate_unit':'bohr','charge':0,'multiplicity':1,'provider':'native','method':'rhf','basis':'sto-3g','max_iterations':1}
        r=run_request({'schema':'comp-chem.request.v1','request_id':'fail','task':{'operation':'qm.single_point','input':q}})
        self.assertEqual(r['status'],'error');self.assertEqual(r['error']['code'],'nonconverged');self.assertIsNone(r['result'])

    def test_python_cli_reports_unimplemented_without_traceback(self):
        import sys
        r=subprocess.run([sys.executable,'-m','comp_chem','migrate'],capture_output=True,text=True)
        self.assertEqual(r.returncode,3);value=json.loads(r.stdout);validate_response(value)
        self.assertEqual(value['status'],'unavailable');self.assertNotIn('Traceback',r.stderr)

class DrugDesignAndViewer(unittest.TestCase):
    def test_optional_request_and_cli_emit_one_valid_result(self):
        import sys
        request={'schema':'comp-chem.request.v1','request_id':'admet','task':{'operation':'admet.profile','input':{'smiles':'CCO'}}}
        r=run_request(request);self.assertEqual(r['status'],'ok')
        from jsonschema import Draft202012Validator
        schema=json.loads(Path('schemas/response-v1.schema.json').read_text(encoding='utf-8'))
        Draft202012Validator(schema).validate(r)
        p=subprocess.run([sys.executable,'-m','comp_chem','admet','--smiles','CCO'],capture_output=True,encoding='utf-8')
        self.assertEqual(p.returncode,0);validate_response(json.loads(p.stdout))
        request['task']['input']['typo']=True
        with self.assertRaises(ValueError):run_request(request)

    def test_converter_uses_existing_adapter_and_reports_losses(self):
        from comp_chem.native import run_request
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);source=root/'ethanol.smi';source.write_text('CCO ethanol\n',encoding='utf-8')
            request={'schema':'comp-chem.request.v1','request_id':'convert','task':{'operation':'convert','input':{'source':str(source),'destination':str(root/'ethanol.sdf')}}}
            r=run_request(request);self.assertEqual(r['status'],'ok');self.assertTrue((root/'ethanol.sdf').is_file())
            self.assertTrue(all(row['identity_preserved'] for row in r['result']['identity_checks']))
            request['task']['input']['destination']=str(root/'ethanol.xyz')
            r=run_request(request);self.assertEqual(r['status'],'error');self.assertFalse((root/'ethanol.xyz').exists())

    def test_database_unicode_atomic_cache_and_offline_replay(self):
        from unittest.mock import patch
        from io import BytesIO
        from benchmarks.properties import fetch_json
        with tempfile.TemporaryDirectory() as folder:
            url='https://pubchem.ncbi.nlm.nih.gov/example'
            with patch('urllib.request.urlopen',return_value=BytesIO('{"name":"äспирин"}'.encode('utf-8'))):
                live=fetch_json(url,folder)
            with patch('urllib.request.urlopen',side_effect=AssertionError('Offline must not use network')):
                self.assertEqual(fetch_json(url,folder,offline=True),live)
            path=next(Path(folder).glob('*.json'));value=json.loads(path.read_text(encoding='utf-8'));value['data']['name']='corrupt';path.write_text(json.dumps(value),encoding='utf-8')
            with self.assertRaisesRegex(RuntimeError,'Invalid cached'):fetch_json(url,folder,offline=True)
            self.assertFalse(list(Path(folder).glob('*.tmp')))
    def test_aspirin_profile_independent_values_and_charge(self):
        from comp_chem.admet import profile
        r=profile('CC(=O)Oc1ccccc1C(=O)O');v={d['id']:d['value'] for d in r['descriptors']}
        self.assertEqual(len(v),26);self.assertAlmostEqual(v['MolWt'],180.159,places=3)
        self.assertAlmostEqual(v['TPSA'],63.6,places=2);self.assertEqual(v['NumHDonors'],1)
        self.assertEqual(v['NumHAcceptors'],3);self.assertGreater(v['qed'],0);self.assertLess(v['qed'],1)
        self.assertTrue(all(x['passed'] for x in r['rules']))
        charged=profile('C[N+](C)(C)C');values={d['id']:d['value'] for d in charged['descriptors']}
        self.assertEqual(values['FormalCharge'],1)
        with self.assertRaises(ValueError):profile('invalid(')

    def test_units_missing_geometry_and_script_escaping(self):
        from comp_chem.visualization import load_spectrum,render
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);csv=root/'s.csv';csv.write_text('x,y\n300,0.5\n200,0.2\n',encoding='utf-8')
            with self.assertRaises(ValueError):load_spectrum(csv,kind='ir',x_unit='nm',y_unit='absorbance')
            spec=load_spectrum(csv,kind='uvvis',x_unit='nm',y_unit='absorbance',label='</script><script>window.PWNED=1</script>')
            with self.assertRaises(ValueError):render(csv,spectra=[spec])
            info=render(root/'out.html',smiles='CCO',spectra=[spec],title='<script>bad()</script>')
            content=(root/'out.html').read_text(encoding='utf-8')
            self.assertFalse(info['generated_3d']);self.assertIn('No supplied 3D geometry',content)
            self.assertFalse('<script>window.PWNED=1</script>' in content)
            from html.parser import HTMLParser
            class Scripts(HTMLParser):
                external=[]
                def handle_starttag(self,tag,attrs):
                    if tag=='script' and dict(attrs).get('src'):self.external.append(dict(attrs)['src'])
            parser=Scripts();parser.feed(content);self.assertEqual(parser.external,[])
            csv.write_text('x,y\n200,nan\n')
            with self.assertRaises(ValueError):load_spectrum(csv,kind='uvvis',x_unit='nm',y_unit='absorbance')

if __name__=='__main__':unittest.main()
