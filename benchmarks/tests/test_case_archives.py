"""Compaction must retain every byte and refuse unsafe deletion targets."""
import json,tempfile,unittest
from unittest import mock
from pathlib import Path
from benchmarks.archive_cases import ROOT,compact,restore,checked_root,checked_case,verify_archive

class CaseArchives(unittest.TestCase):
    def setUp(self):(ROOT/'target').mkdir(exist_ok=True)
    def test_roundtrip_and_overwrite_protection(self):
        with tempfile.TemporaryDirectory(dir=ROOT/'target') as folder:
            run=Path(folder);(run/'manifest.json').write_text(json.dumps(dict(engine_sha256='engine')))
            case=run/'dudez/cases/AA2AR/0123456789abcdef';case.mkdir(parents=True)
            (case/'task.json').write_text(json.dumps(dict(benchmark='dudez',pdb_id='AA2AR',out=str(case),engine_sha256='engine',cache_key='key')))
            (case/'result.json').write_text(json.dumps(dict(cache_key='key',status='ok')))
            (case/'coordinates.dat').write_bytes(bytes(range(256))*100)
            original={p.name:p.read_bytes() for p in case.iterdir()}
            result=compact(run,batch=1,min_age=0,remove=True)
            self.assertFalse(case.exists())
            archive=run/'dudez'/result['path'];self.assertEqual(len(verify_archive(archive)['files']),3)
            restore(run,archive)
            self.assertEqual({p.name:p.read_bytes() for p in case.iterdir()},original)
            (case/'coordinates.dat').write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError,'overwrite'):restore(run,archive)

    def test_roots_and_unrecognized_leaves_are_rejected(self):
        with self.assertRaisesRegex(ValueError,'Historical'):checked_root(ROOT/'benchmarks/results/run_v1')
        with self.assertRaisesRegex(ValueError,'inside the workspace'):checked_root(ROOT.parent)
        with tempfile.TemporaryDirectory(dir=ROOT/'target') as folder:
            run=Path(folder)
            with self.assertRaisesRegex(ValueError,'recognized task leaf'):checked_case(run,run/'dudez/cases')

    def test_failed_archive_verification_never_removes_sources(self):
        with tempfile.TemporaryDirectory(dir=ROOT/'target') as folder:
            run=Path(folder);(run/'manifest.json').write_text(json.dumps(dict(engine_sha256='engine')))
            case=run/'dudez/cases/AA2AR/0123456789abcdef';case.mkdir(parents=True)
            (case/'task.json').write_text(json.dumps(dict(benchmark='dudez',pdb_id='AA2AR',out=str(case),engine_sha256='engine',cache_key='key')))
            (case/'result.json').write_text(json.dumps(dict(cache_key='key',status='ok')))
            original={p.name:p.read_bytes() for p in case.iterdir()}
            with mock.patch('benchmarks.archive_cases.verify_archive',side_effect=ValueError('verification failed')):
                with self.assertRaisesRegex(ValueError,'verification failed'):compact(run,batch=1,min_age=0,remove=True)
            self.assertEqual({p.name:p.read_bytes() for p in case.iterdir()},original)
            self.assertFalse((run/'dudez/case-archive-index.json').exists())
