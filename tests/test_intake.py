import json,tempfile,unittest
from pathlib import Path
from tools.import_requirements import ingest
from comp_chem.contracts import validate_result

class Intake(unittest.TestCase):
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
