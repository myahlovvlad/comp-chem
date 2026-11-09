import json,tempfile,unittest
from pathlib import Path
from tools.import_requirements import ingest, scan_requirements, refresh_intake
from comp_chem.contracts import validate_result

class Intake(unittest.TestCase):
    def test_multisegment_definitions_ignore_references_and_fences(self):
        text='Mention FR-SPEC-IR-01\n| FR-SPEC-IR-01 | IR |\n~~~text\n| FR-FAKE-01 | example |\n~~~\n| NFR-REL-01 | repeat |\n'
        rows=scan_requirements(text,'s')
        self.assertEqual([(r['id'],r['line']) for r in rows],[('FR-SPEC-IR-01',2),('NFR-REL-01',6)])
        with self.assertRaisesRegex(ValueError,'Duplicate'):scan_requirements(text+'| FR-SPEC-IR-01 | twice |\n','s')

    def test_refresh_preserves_original_evidence_metadata(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);source=root/'s.txt';source.write_bytes(b'\xef\xbb\xbf# Source\r\n| FR-SPEC-IR-01 | IR |\r\n```python\r\nraise RuntimeError()\r\n```\r\n')
            original=ingest([('s',source)],root/'out')
            updated=refresh_intake(root/'out')
            self.assertEqual(updated['documents'],original['documents'])
            self.assertEqual(updated['examples'],original['examples'])
            self.assertEqual(updated['requirements'][0]['id'],'FR-SPEC-IR-01')

    def test_all_srd_definitions_are_indexed_once(self):
        import re
        expected=re.findall(r'^\| ((?:FR|NFR)-[A-Z0-9-]+) \|',Path('docs/requirements/sources/technical-srd.md').read_text(encoding='utf-8'),re.M)
        data=json.loads(Path('docs/requirements/intake.json').read_text(encoding='utf-8'))
        actual=[r['id'] for r in data['requirements'] if r['source']=='technical-srd']
        self.assertEqual(len(expected),77)
        self.assertCountEqual(actual,expected)
    def test_import_preserves_source_and_never_executes_examples(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);source=root/'опыт.txt';text='# Test\n| FR-DESC-01 | test |\n```python\nraise RuntimeError("must not run")\n```\n';source.write_text(text,encoding='utf-8');r=ingest([('sample',source)],root/'out')
            self.assertEqual((root/'out/sources/sample.md').read_text(encoding='utf-8'),text);self.assertEqual(r['examples'][0]['status'],'unverified_example');self.assertEqual(r['requirements'][0]['status'],'proposed')
    def test_source_names_cannot_traverse_outside_intake(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);source=root/'s.txt';source.write_text('text')
            with self.assertRaises(ValueError):ingest([('../bad',source)],root/'out')
    def test_nonfinite_and_unavailable_sentinels_are_rejected(self):
        base=dict(id='a',status='available',value=float('nan'),value_type='number',unit='',provider='test',method='test',reason=None)
        with self.assertRaises(ValueError):validate_result(base)
        with self.assertRaises(ValueError):validate_result(dict(base,status='unavailable',value=0.0,value_type=None,reason='missing'))
        validate_result(dict(base,status='unavailable',value=None,value_type=None,reason='missing'))
    def test_four_supplied_documents_are_indexed(self):
        data=json.loads(Path('docs/requirements/intake.json').read_text(encoding='utf-8'));self.assertEqual(len(data['documents']),4);self.assertGreaterEqual(len(data['requirements']),60);self.assertGreaterEqual(len(data['examples']),50)
if __name__=='__main__':unittest.main()
