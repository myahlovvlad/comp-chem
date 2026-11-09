"""Optional RDKit and imported-data providers; no implicit network or 3D generation."""
from pathlib import Path
import json,math,re

def _normalize(identifier,entry,*,provider='rdkit',components=None):
    value=entry.get('value');status=entry.get('status','unavailable')
    kind='boolean' if isinstance(value,bool) else 'integer' if isinstance(value,int) else 'number' if isinstance(value,float) else 'text' if isinstance(value,str) else 'vector' if isinstance(value,list) and all(isinstance(x,(int,float)) for x in value) else 'records' if isinstance(value,list) else 'record' if isinstance(value,dict) else None
    def finite(v):return math.isfinite(v) if isinstance(v,float) else all(finite(x) for x in v) if isinstance(v,list) else all(finite(x) for x in v.values()) if isinstance(v,dict) else True
    if not finite(value):status='unavailable';value=None;kind=None;entry=dict(entry,reason='Nonfinite provider result')
    if isinstance(value,list) and all(isinstance(x,str) for x in value):kind='text_vector'
    result=dict(id=identifier,status=status,value=value if status=='available' else None,value_type=kind if status=='available' else None,unit=entry.get('unit') or '',method=entry.get('method',''),provider=provider,reason=entry.get('reason'),source=entry.get('source'),conditions=entry.get('conditions',{}))
    if components is not None:result['components']=components
    return result

def rdkit_catalog():
    from rdkit import rdBase
    from rdkit.Chem import Descriptors
    entries=[dict(id=name,family='rdkit_2d',unit='Da' if name in ['MolWt','ExactMolWt','HeavyAtomMolWt'] else '',requires_3d=False,value_type='number',method='RDKit '+rdBase.rdkitVersion) for name,_ in Descriptors._descList]
    for family,n in [('WHIM',114),('GETAWAY',273),('RDF',210),('MORSE',224),('AUTOCORR2D',192),('AUTOCORR3D',80),('BCUT2D',8)]:entries.append(dict(id=family,family='vector',requires_3d=family not in ['AUTOCORR2D','BCUT2D'],value_type='vector',components=[f'{family}_{i}' for i in range(n)],method='RDKit '+rdBase.rdkitVersion))
    for name in ['PMI1','PMI2','PMI3','NPR1','NPR2','RadiusOfGyration','Asphericity','Eccentricity','InertialShapeFactor','SpherocityIndex','SASA']:entries.append(dict(id=name,family='geometry',requires_3d=True,value_type='number',method='RDKit '+rdBase.rdkitVersion))
    for name in ['FormalCharge','InChI','InChIKey','MolecularFormula','BRICS_fragments','RECAP_fragments','functional_groups','pharmacophore_features','RHF_frontier_orbitals']:entries.append(dict(id=name,family='identity/fragments/import',requires_3d=name=='RHF_frontier_orbitals',method='Explicit RDKit or imported-data provider'))
    units={'MolWt':'Da','ExactMolWt':'Da','HeavyAtomMolWt':'Da','TPSA':'angstrom^2','LabuteASA':'angstrom^2','MolMR':'cm^3/mol','FormalCharge':'e','MaxPartialCharge':'e','MinPartialCharge':'e','MaxAbsPartialCharge':'e','MinAbsPartialCharge':'e'}
    for entry in entries:
        if entry['id'] in units:entry['unit']=units[entry['id']]
    unique={x['id']:x for x in entries};return dict(schema='comp-chem.descriptor-catalog.v1',provider='rdkit',version=rdBase.rdkitVersion,descriptors=list(unique.values()))

def rdkit_record(record,selected,seed=42,qm_report=None,**parameters):
    from rdkit import Chem,rdBase
    from rdkit.Chem import Descriptors,rdMolDescriptors as RD
    from benchmarks.preparation import read_molecule
    from benchmarks.descriptors import checked,molecule as legacy
    from benchmarks.properties import missing,value
    identifier=record.get('id','molecule')
    try:
        mol=read_molecule(record['file']) if 'file' in record else Chem.MolFromSmiles(record['smiles'])
        if mol is None or mol.GetNumAtoms()==0:raise ValueError('Invalid or empty molecule')
        if mol.GetNumHeavyAtoms()>512:raise ValueError('512 heavy-atom budget exceeded')
        Chem.SanitizeMol(mol);heavy=Chem.RemoveHs(mol);methods=dict(Descriptors._descList)
        requested=selected or [x['id'] for x in rdkit_catalog()['descriptors']]
        geom=mol.GetNumConformers()>0 and mol.GetConformer().Is3D();explicit=Chem.AddHs(mol,addCoords=geom)
        vectors={'WHIM':RD.CalcWHIM,'GETAWAY':RD.CalcGETAWAY,'RDF':RD.CalcRDF,'MORSE':RD.CalcMORSE,'AUTOCORR2D':RD.CalcAUTOCORR2D,'AUTOCORR3D':RD.CalcAUTOCORR3D,'BCUT2D':RD.BCUT2D}
        geometry={n:getattr(RD,'Calc'+n) for n in ['PMI1','PMI2','PMI3','NPR1','NPR2','RadiusOfGyration','Asphericity','Eccentricity','InertialShapeFactor','SpherocityIndex']};cache={};extra=None;results=[]
        dims={x['id']:len(x['components']) for x in rdkit_catalog()['descriptors'] if 'components' in x}
        aliases={'molecular_weight':'MolWt','crippen_logp':'MolLogP','tpsa':'TPSA','heavy_atoms':'HeavyAtomCount','formula':'MolecularFormula','geometry.sasa':'SASA','3D_MoRSE':'MORSE','HBD':'NumHDonors','HBA':'NumHAcceptors'}
        for original in requested:
            name=aliases.get(original,original.removeprefix('rdkit:'));component=re.fullmatch(r'(WHIM|GETAWAY|RDF|MORSE|AUTOCORR2D|AUTOCORR3D|BCUT2D)_(\d+)',name);base=component[1] if component else name
            if base not in cache:
                if base in vectors:
                    needs3d=base not in ['AUTOCORR2D','BCUT2D'];entry=checked(lambda:vectors[base](explicit if needs3d else heavy),method='RDKit '+rdBase.rdkitVersion) if geom or not needs3d else missing('Requires supplied 3D conformer; no coordinates generated')
                    if entry['status']=='available' and len(entry['value'])!=dims[base]:entry=missing(f'Provider component count changed: expected {dims[base]}, got {len(entry["value"])}')
                elif base in geometry:entry=checked(lambda:geometry[base](explicit),method='RDKit supplied 3D conformer') if geom else missing('Requires supplied 3D conformer')
                elif base in methods:entry=checked(lambda:methods[base](heavy),unit='Da' if base in ['MolWt','ExactMolWt','HeavyAtomMolWt'] else 'angstrom^2' if base in ['TPSA','LabuteASA'] else 'cm^3/mol' if base=='MolMR' else 'e' if base in ['MaxPartialCharge','MinPartialCharge','MaxAbsPartialCharge','MinAbsPartialCharge'] else '',method='RDKit '+rdBase.rdkitVersion)
                elif base=='FormalCharge':entry=checked(lambda:Chem.GetFormalCharge(heavy),unit='e',method='RDKit '+rdBase.rdkitVersion)
                elif base=='InChI':entry=checked(lambda:Chem.MolToInchi(heavy),method='RDKit/InChI')
                elif base=='InChIKey':entry=checked(lambda:Chem.MolToInchiKey(heavy),method='RDKit/InChI')
                elif base=='MolecularFormula':entry=checked(lambda:RD.CalcMolFormula(heavy),method='RDKit Hill formula')
                else:
                    if extra is None:extra=legacy(mol,qm_report=qm_report)['descriptors']
                    entry=extra.get(base,missing('No registered provider/model or required data missing'))
                cache[base]=entry
                if base in ['InChI','InChIKey'] and entry.get('value')=='':cache[base]=missing('Identifier generation failed for this structure')
            entry=dict(cache[base]);labels=None
            if component and entry['status']=='available':
                i=int(component[2]);entry=value(entry['value'][i],method=entry['method']) if i<len(entry['value']) else missing('Component index outside provider vector')
            elif base in vectors and entry['status']=='available':labels=[f'{base}_{i}' for i in range(len(entry['value']))]
            results.append(_normalize(original,entry,components=labels))
        return dict(id=identifier,status='ok',descriptors=results,provenance={'provider':'rdkit','version':rdBase.rdkitVersion,'seed':seed,'geometry':'supplied' if geom else 'absent','generated_3d':False,'hydrogen_policy':'RDKit AddHs; missing H coordinates added around supplied heavy atoms when geometry is present'})
    except Exception as exc:return dict(id=identifier,status='error',error=f'{type(exc).__name__}: {exc}',descriptors=[])

def properties(identifier,provider='pubchem',*,allow_network=False,cache='target/property-cache',namespace='cid'):
    from benchmarks import properties as database
    if provider=='pubchem':return database.pubchem(identifier,namespace=namespace,cache=cache,offline=not allow_network)
    if provider=='chembl':return database.chembl(identifier,cache=cache,offline=not allow_network)
    raise ValueError('Provider must be pubchem or chembl')

def reaction(reaction_smiles):
    from benchmarks.descriptors import reaction as impl
    return impl(reaction_smiles)

def spectrum(file,axis_unit,intensity_unit,kind='generic',**kwargs):
    from benchmarks.descriptors import spectrum as impl
    return impl(file,axis_unit,intensity_unit,kind,**kwargs)
