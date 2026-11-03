import json,sqlite3,tempfile,unittest
from contextlib import closing
from pathlib import Path
from comp_chem.compute import ExecutionBudget,cpu_count,run_batch,state_lock

class Scheduling(unittest.TestCase):
    def test_nested_threads_cannot_exceed_cpu_budget(self):
        with self.assertRaises(ValueError):ExecutionBudget.resolve(cpu_count()+1,1)
        budget=ExecutionBudget.resolve('auto',1);self.assertLessEqual(budget.workers*budget.threads_per_job,budget.cpu_budget)
    def test_parallel_order_resume_and_failed_records_are_preserved(self):
        records=[{'id':str(i),'smiles':'bad' if i==3 else ['CCO','c1ccccc1'][i%2]} for i in range(10)]
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);args=dict(state=root/'state.sqlite',output=root/'result.jsonl',workers=min(cpu_count(),2),chunk_size=2)
            report=run_batch(records,['formula','topology.wiener'],**args);self.assertEqual(report['counts'],{'error':1,'ok':9})
            values=[json.loads(l) for l in args['output'].read_text(encoding='utf-8').splitlines()][1:];self.assertEqual([r['id'] for r in values],[str(i) for i in range(10)])
            again=run_batch(records,['formula','topology.wiener'],resume=True,**args);self.assertEqual(again['counts'],report['counts'])
            with closing(sqlite3.connect(args['state'])) as db:self.assertEqual(db.execute('SELECT max(attempts) FROM jobs').fetchone()[0],1)
            with self.assertRaises(ValueError):run_batch(records,['molecular_weight'],resume=True,**args)
    def test_timeout_terminates_worker_and_retains_denominator(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);r=run_batch([{'id':'a','smiles':'CCO'}],['formula'],state=root/'s.db',output=root/'o.jsonl',workers=1,timeout=.001,chunk_size=1)
            self.assertEqual(r['counts'],{'timeout':1});self.assertEqual(r['total'],1)
    def test_stale_running_job_restarts_after_parent_interruption(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);args=dict(state=root/'s.db',output=root/'o.jsonl',workers=1,chunk_size=1);records=[{'id':'a','smiles':'CCO'}]
            run_batch(records,['formula'],**args)
            with closing(sqlite3.connect(args['state'])) as db:db.execute("UPDATE jobs SET status='running'");db.commit()
            r=run_batch(records,['formula'],resume=True,**args);self.assertEqual(r['counts'],{'ok':1})
    def test_state_has_only_one_controller(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'s.db'
            with state_lock(path):
                with self.assertRaises(RuntimeError):
                    with state_lock(path):pass
if __name__=='__main__':unittest.main()
