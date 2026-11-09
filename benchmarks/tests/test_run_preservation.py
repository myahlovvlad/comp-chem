"""A rerun must not relabel or overwrite historical scientific evidence."""
import json,tempfile,unittest,zipfile
from pathlib import Path
from benchmarks.run_iteration import ROOT,resume_manifest,sha
from benchmarks.verify_physics import evaluation_destination

class Preservation(unittest.TestCase):
    def test_historical_run_and_descendants_are_protected_before_any_read(self):
        for name in ['baseline_v0','parameter_only','run_v1']:
            for suffix in ['', '/nested']:
                with self.assertRaisesRegex(ValueError,'Historical'):
                    resume_manifest(ROOT/'benchmarks/results'/(name+suffix),Path('absent'),[])
                with self.assertRaisesRegex(ValueError,'Historical'):
                    evaluation_destination(ROOT,ROOT/'benchmarks/results'/(name+suffix))

    def test_resume_preserves_archive_and_refuses_changed_engine_or_sealed_run(self):
        with tempfile.TemporaryDirectory() as folder:
            out=Path(folder);engine=out/'engine';engine.write_bytes(b'engine1')
            self.assertIsNone(resume_manifest(out,engine,['casf2016']))
            archive=out/'source.zip'
            with zipfile.ZipFile(archive,'w') as z:z.writestr('Cargo.toml','fixture')
            manifest=dict(status='running',engine_sha256=sha(engine),datasets=['casf2016'],
                          source_archive_sha256=sha(archive),native_source_sha256={})
            target=out/'manifest.json';target.write_text(json.dumps(manifest))
            self.assertEqual(resume_manifest(out,engine,['casf2016']),manifest)
            self.assertEqual(sha(archive),manifest['source_archive_sha256'])
            with self.assertRaisesRegex(ValueError,'Dataset selection'):
                resume_manifest(out,engine,['posebusters'])
            engine.write_bytes(b'engine2')
            with self.assertRaisesRegex(ValueError,'Engine changed'):
                resume_manifest(out,engine,['casf2016'])
            engine.write_bytes(b'engine1');manifest['status']='complete';target.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError,'Completed'):
                resume_manifest(out,engine,['casf2016'])
