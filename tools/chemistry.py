"""Runnable chemistry utilities backed by native Rust, RDKit and Open Babel.
Use --help and each subcommand's --help for the explicit provider/format contract.
"""
import sys,argparse,json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from rdkit import Chem
from benchmarks.preparation import read_molecule
from benchmarks import descriptors,properties,conversions

def write(data,out):
    text=json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n'
    if out:
        p=Path(out);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text,encoding='utf-8')
    else:print(text)

def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    m=sub.add_parser('molecule');source=m.add_mutually_exclusive_group(required=True);source.add_argument('--smiles');source.add_argument('--input');m.add_argument('--qm-report');m.add_argument('--observations');m.add_argument('--out')
    r=sub.add_parser('reaction');r.add_argument('reaction_smiles');r.add_argument('--observations');r.add_argument('--out')
    s=sub.add_parser('spectrum');s.add_argument('input');s.add_argument('--axis-unit',required=True);s.add_argument('--intensity-unit',required=True);s.add_argument('--kind',choices=['generic','uvvis','ir','raman','nmr','ms'],default='generic');s.add_argument('--observations');s.add_argument('--concentration-molar',type=float);s.add_argument('--path-cm',type=float);s.add_argument('--out')
    c=sub.add_parser('complex');c.add_argument('--protein',required=True);c.add_argument('--ligand',required=True);c.add_argument('--out')
    d=sub.add_parser('docking');d.add_argument('--report',required=True);d.add_argument('--out')
    q=sub.add_parser('properties');q.add_argument('identifier');q.add_argument('--provider',choices=['pubchem','chembl','nist'],default='pubchem');q.add_argument('--namespace',choices=['cid','name','smiles','inchikey'],default='name');q.add_argument('--cache',default='target/property-cache');q.add_argument('--out')
    cv=sub.add_parser('convert');cv.add_argument('source');cv.add_argument('destination');cv.add_argument('--input-format');cv.add_argument('--output-format');cv.add_argument('--allow-loss',action='store_true');cv.add_argument('--template')
    opt=sub.add_parser('optimize');opt.add_argument('source');opt.add_argument('destination');opt.add_argument('--forcefield',choices=['MMFF94','MMFF94s','UFF'],default='MMFF94');opt.add_argument('--seed',type=int,default=42)
    cat=sub.add_parser('catalysis');cat.add_argument('--product-mol',type=float,required=True);cat.add_argument('--active-site-mol',type=float,required=True);cat.add_argument('--time-sec',type=float,required=True);cat.add_argument('--source',required=True);cat.add_argument('--out')
    kin=sub.add_parser('arrhenius');kin.add_argument('input');kin.add_argument('--out')
    therm=sub.add_parser('reaction-energy');therm.add_argument('input');therm.add_argument('--out')
    a=p.parse_args()
    if a.command in ['catalysis','arrhenius','reaction-energy']:
        from benchmarks import derived
        result=derived.catalysis(a.product_mol,a.active_site_mol,a.time_sec,a.source) if a.command=='catalysis' else derived.arrhenius(a.input) if a.command=='arrhenius' else derived.reaction_energetics(a.input)
    elif a.command=='molecule':
        mol=Chem.MolFromSmiles(a.smiles) if a.smiles is not None else read_molecule(a.input)
        if mol is None:raise ValueError('Invalid molecule')
        result=descriptors.molecule(mol,a.qm_report)
    elif a.command=='reaction':result=descriptors.reaction(a.reaction_smiles)
    elif a.command=='spectrum':result=descriptors.spectrum(a.input,a.axis_unit,a.intensity_unit,a.kind,concentration_molar=a.concentration_molar,path_cm=a.path_cm)
    elif a.command=='complex':result=descriptors.complex_descriptors(a.protein,read_molecule(a.ligand))
    elif a.command=='docking':
        data=json.loads(Path(a.report).read_text(encoding='utf-8-sig'));poses=data.get('poses',[])
        if not poses:raise ValueError('Report has no poses')
        result=dict(entity='docking_system',method=data.get('score_model',data.get('method','native engine report')),descriptors=dict(pose_count=properties.value(len(poses)),ranked_scores=properties.value([p['score'] for p in poses],method='native empirical score; not binding free energy'),intermolecular_scores=properties.value([p.get('intermolecular_score',p.get('intermolecular')) for p in poses]),strain_energies=properties.value([p.get('strain_energy',p.get('strain')) for p in poses],'kcal/mol','native UFF strain relative to input conformer')),interpretation=['Score ranks poses under this model. It is not an experimental Kd, Ki or binding Gibbs energy.'])
    elif a.command=='properties':
        if a.provider=='nist':
            from benchmarks.nist import query
            result=query(a.identifier,a.cache)
        else:result=properties.pubchem(a.identifier,a.namespace,a.cache) if a.provider=='pubchem' else properties.chembl(a.identifier,a.cache)
    elif a.command=='convert':result=conversions.convert(a.source,a.destination,a.input_format,a.output_format,a.allow_loss,a.template)
    elif a.command=='optimize':result=conversions.optimize(a.source,a.destination,a.forcefield,a.seed)
    if getattr(a,'observations',None):result['sourced_observations']=properties.import_observations(a.observations,result.get('entity_id'))
    write(result,getattr(a,'out',None))
if __name__=='__main__':
    try:main()
    except (ValueError,RuntimeError,OSError) as exc:raise SystemExit(f'chemistry: {exc}')
