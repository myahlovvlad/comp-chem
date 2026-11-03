"""Trace the implemented slice without promoting the entire imported SRD."""
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
def main():
    intake=json.loads((ROOT/'docs/requirements/intake.json').read_text(encoding='utf-8'))
    performance=json.loads((ROOT/'reference/descriptors/performance.json').read_text(encoding='utf-8'))
    mappings={
        'FR-DESC-01':('partial',['crates/chem-descriptors/src/typed.rs','comp_chem/providers.py'],'Molecule/atom registry delivered; unified reaction descriptor registry remains separate'),
        'FR-DESC-02':('partial',['docs/descriptor-capabilities.json'],'2D/3D and existing RHF data import; general QC/MD models absent'),
        'FR-DESC-03':('partial',['reference/descriptors/performance.json'],f"Ordered Rayon batch: measured {performance['speedup_compute']:.2f}x computation, {performance['speedup_wall']:.2f}x full-call speedup on 8 logical threads; not validated on eight independent physical cores"),
        'FR-COMPUTE-01':('partial',['comp_chem/compute.py','reference/descriptors/integration/receipt.json'],'Rayon plus Python SQLite job controller; not a separate native chem-compute crate'),
        'FR-META-01':('partial',['comp_chem/api.py','comp_chem/compute.py'],'Input/engine/provider hashes, versions and parameters for this slice; not a project-wide manifest standard'),
        'FR-CLI-01':('partial',['tools/descriptors.py'],'Descriptor catalog/compute/batch/status/properties; no unified whole-project CLI'),
        'FR-DB-05':('partial',['benchmarks/properties.py'],'Explicit offline cache reading; ETag/version negotiation still pending'),
        'NFR-REL-01':('validated_for_slice',['reference/descriptors/integration/receipt.json'],'Exact ordered equality plus resume/error/timeout checks; not all stochastic subsystems'),
        'NFR-SEC-01':('partial',['comp_chem/compute.py','crates/chem-workflow/src/bin/descriptor-bridge.rs'],'Size/atom/CPU/time budgets and worker isolation; no OS memory sandbox or completed fuzz campaign'),
        'NFR-SEC-02':('partial',['tests/test_descriptors.py'],'New facade network access is opt-in and tested; rate limiter still pending'),
        'NFR-OBS-01':('partial',['comp_chem/compute.py'],'Structured states, reasons and run manifests; project-wide tracing/thiserror migration pending'),
        'NFR-PLAT-01':('partial',['reference/descriptors/integration/receipt.json'],'Windows tested; Linux matrix not executed'),
        'NFR-PERF-01':('measured_for_slice',['reference/descriptors/performance.json'],'Fixed synthetic batch only; throughput is reproducible, broad chemistry/docking performance remains separate')
    }
    rows=[]
    for requirement in intake['requirements']:
        state,paths,reason=mappings.get(requirement['id'],('not_evaluated_in_this_increment',[],'Imported proposal; this iteration does not establish implementation or acceptance'))
        rows.append(dict(id=requirement['id'],source=requirement['source'],line=requirement['line'],status=state,evidence=paths,scope=reason))
    data=dict(schema='comp-chem.requirement-coverage.v1',system='descriptor-engine',policy='Coverage is scoped to this increment; linked evidence is not whole-requirement acceptance',requirements=rows)
    (ROOT/'docs/requirements/coverage.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
