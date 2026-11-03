"""Explicit format conversion routes with loss/provenance sidecars.
Open Babel supplies MOL2/CML/SMILES/InChI adapters; native Rust I/O remains
unchanged. PDBQT is treated as a docking interchange format, not full topology.
"""
from __future__ import annotations
import json,hashlib,os
from pathlib import Path
FORMATS={'sdf','mol','mol2','xyz','pdb','pdbqt','smi','can','inchi','cml'}
ALIASES={'smiles':'smi','ism':'smi','sd':'sdf'}
LOSS={
 'xyz':['bond orders','formal charges','stereochemical annotations','residue identity','molecule properties'],
 'pdb':['general aromatic/bond-order encoding','arbitrary molecule properties','unambiguous stereochemical annotations'],
 'pdbqt':['general bond orders/topology','exact charge precision','arbitrary properties','full identity without original template'],
 'smi':['3D coordinates','residue identity','arbitrary properties'],
 'can':['3D coordinates','residue identity','arbitrary properties'],
 'inchi':['3D coordinates','residue identity','arbitrary properties'],
 'mol2':['arbitrary SDF properties; cross-tool atom typing may differ','isotope labels are not reliably portable in MOL2'],
 'mol':['multi-record container; arbitrary SDF properties'],
}
def normalized(fmt):
    f=ALIASES.get(fmt.lower().lstrip('.'),fmt.lower().lstrip('.'))
    if f not in FORMATS:raise ValueError(f'Unsupported format {fmt}; supported: {sorted(FORMATS)}')
    return f

def convert(source,dest,input_format=None,output_format=None,allow_loss=False,template=None):
    from openbabel import pybel,openbabel
    source,dest=Path(source),Path(dest);inf=normalized(input_format or source.suffix);outf=normalized(output_format or dest.suffix)
    if inf=='cml' and any(s in source.read_text(encoding='utf-8-sig').upper() for s in ['<!DOCTYPE','<!ENTITY']):raise ValueError('CML DTD/external entities are disabled')
    if source.resolve()==dest.resolve():raise ValueError('Input and output must differ')
    if inf=='pdbqt' and template is None:raise ValueError('PDBQT lacks bond orders: provide --template SDF/MOL2 for exact native atom mapping, or use the original topology. Automatic topology invention is disabled.')
    losses=LOSS.get(outf,[])
    if inf in ['xyz','pdb']:losses=losses+['Input topology/charge perception is inferred; exact recovery from coordinates is not guaranteed']
    if losses and not allow_loss:raise ValueError('Conversion may lose information: '+', '.join(losses)+'; explicitly pass --allow-loss to write with a loss report')
    if inf=='pdbqt':return pdbqt_to_template(source,dest,template,outf,allow_loss)
    mols=read_all(inf,source)
    if not mols:raise ValueError('No molecules were read')
    if outf in ['mol','pdb','cml','pdbqt'] and len(mols)>1:raise ValueError(f'Multi-record output to {outf} is not supported by this route; choose SDF or split records explicitly')
    if outf in ['xyz','pdb','pdbqt'] and any(m.OBMol.GetDimension()!=3 for m in mols):raise ValueError('3D output requires supplied 3D coordinates; no zero/fake geometry is generated. Embed or optimize separately first.')
    if outf=='pdbqt':raise ValueError('PDBQT preparation must assign charges/types/torsion tree. Use chem-workflow prepare or dock; general Open Babel conversion is deliberately not substituted for preparation.')
    depiction_generated=outf in ['sdf','mol'] and any(m.OBMol.GetDimension()==0 for m in mols)
    dest.parent.mkdir(parents=True,exist_ok=True);tmp=dest.with_name(dest.name+'.partial');write_all(outf,tmp,mols)
    if not tmp.is_file() or not tmp.stat().st_size:raise ValueError('Conversion produced an empty file')
    # Read the actual written output before replacing the destination.
    reread=read_all(outf,tmp)
    if len(reread)!=len(mols):raise ValueError('Record count changed during conversion')
    evidence=[]
    for before,after in zip(mols,reread):
        if before.OBMol.NumAtoms()!=after.OBMol.NumAtoms() and outf not in ['smi','can','inchi']:raise ValueError('Atom count changed during conversion')
        first=before.write('can').split()[0];second=after.write('can').split()[0];evidence.append(dict(atoms_in=before.OBMol.NumAtoms(),atoms_out=after.OBMol.NumAtoms(),canonical_input=first,canonical_output=second,identity_preserved=first==second))
        if first!=second and not allow_loss:raise ValueError('Chemical identity changed in roundtrip; output not accepted')
    if any(not e['identity_preserved'] for e in evidence):losses=list(losses)+['Canonical chemical identity changed on readback; see per-record identity_checks']
    tmp.replace(dest)
    report=dict(backend='Open Babel '+openbabel.OBReleaseVersion()+'; RDKit InChI/CML profile adapters',source=str(source),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),destination=str(dest),destination_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),input_format=inf,output_format=outf,records=len(mols),declared_losses=losses,identity_checks=evidence)
    report['generated_2d_depiction']=depiction_generated
    dest.with_name(dest.name+'.conversion.json').write_text(json.dumps(report,indent=2));return report

def pdbqt_to_template(source,dest,template,outf,allow_loss=False):
    from rdkit import Chem
    from benchmarks.preparation import read_molecule
    if outf not in ['sdf','mol','pdb','xyz']:raise ValueError('Template-backed PDBQT route supports SDF/MOL/PDB/XYZ')
    if str(template).startswith('smiles:'):
        mol=Chem.MolFromSmiles(str(template)[7:])
        if mol is None:raise ValueError('Invalid native template SMILES')
        mol=Chem.AddHs(mol)
    else:mol=read_molecule(template)
    models=[];current=[]
    for line in Path(source).read_text(encoding='utf-8-sig').splitlines():
        if line.startswith(('ATOM  ','HETATM')):current.append(line)
        if line.startswith('ENDMDL'):
            if current:models.append(current);current=[]
    if current:models.append(current)
    if not models:raise ValueError('No PDBQT poses')
    if len(models)>1 and outf!='sdf':raise ValueError('Use SDF for multiple PDBQT models')
    outputs=[]
    for lines in models:
        if len(lines)!=mol.GetNumAtoms():raise ValueError('Template must contain all native explicit H and exact native atom IDs')
        conf=Chem.Conformer(mol.GetNumAtoms());used=set()
        for line in lines:
            i=int(line[6:11])-1
            if i in used or i<0 or i>=mol.GetNumAtoms():raise ValueError('Template serial mapping mismatch')
            used.add(i);atom_type=line[77:].strip();element={'A':'C','NA':'N','OA':'O','SA':'S','HD':'H','HS':'H'}.get(atom_type,atom_type)
            if mol.GetAtomWithIdx(i).GetSymbol()!=element:raise ValueError('Template element mismatch')
            conf.SetAtomPosition(i,tuple(float(line[a:b]) for a,b in [(30,38),(38,46),(46,54)]))
        copy=Chem.Mol(mol);copy.RemoveAllConformers();copy.AddConformer(conf)
        for line in lines:copy.GetAtomWithIdx(int(line[6:11])-1).SetDoubleProp('pdbqt_charge',float(line[70:76]))
        Chem.CreateAtomDoublePropertyList(copy,'pdbqt_charge');copy.SetProp('PDBQTAtomTypes',json.dumps([line[77:].strip() for line in sorted(lines,key=lambda l:int(l[6:11]))]))
        check=Chem.Mol(copy);Chem.RemoveStereochemistry(check);Chem.AssignStereochemistryFrom3D(check,replaceExistingTags=True)
        if Chem.MolToSmiles(Chem.RemoveHs(check),isomericSmiles=True)!=Chem.MolToSmiles(Chem.RemoveHs(copy),isomericSmiles=True):raise ValueError('PDBQT coordinates do not preserve template stereochemistry')
        outputs.append(copy)
    dest=Path(dest);dest.parent.mkdir(parents=True,exist_ok=True)
    if outf=='sdf':
        with Chem.SDWriter(str(dest)) as writer:
            for m in outputs:writer.write(m)
    else:
        text={'mol':Chem.MolToMolBlock,'pdb':Chem.MolToPDBBlock,'xyz':Chem.MolToXYZBlock}[outf](outputs[0]);dest.write_text(text)
    report=dict(backend='RDKit template-backed native PDBQT serial mapping',source=str(source),template=str(template),records=len(outputs),declared_losses=['Torsion-tree records are not reconstructed in the target format; template supplies chemistry. SDF retains PDBQT charge/type properties; other formats may lose them.'])
    dest.with_name(dest.name+'.conversion.json').write_text(json.dumps(report,indent=2));return report

def optimize(source,dest,forcefield='MMFF94',seed=42):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from benchmarks.preparation import read_molecule
    if forcefield not in ['MMFF94','MMFF94s','UFF']:raise ValueError('RDKit optimizer supports MMFF94/MMFF94s/UFF; GAFF/CGenFF/OPLS need explicit external parameterization')
    mol=read_molecule(source);mol=Chem.AddHs(mol,addCoords=True)
    if mol.GetNumConformers()==0 or not mol.GetConformer().Is3D():
        params=AllChem.ETKDGv3();params.randomSeed=seed
        if AllChem.EmbedMolecule(mol,params)!=0:raise ValueError('RDKit ETKDG embedding failed')
    if forcefield=='UFF':
        if not AllChem.UFFHasAllMoleculeParams(mol):raise ValueError('RDKit UFF parameters missing')
        ff=AllChem.UFFGetMoleculeForceField(mol)
    else:
        if not AllChem.MMFFHasAllMoleculeParams(mol):raise ValueError('RDKit MMFF parameters missing')
        props=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant=forcefield);ff=AllChem.MMFFGetMoleculeForceField(mol,props)
    initial=ff.CalcEnergy();status=ff.Minimize(maxIts=1000,forceTol=1e-4,energyTol=1e-7);energy=ff.CalcEnergy();path=Path(dest);path.parent.mkdir(parents=True,exist_ok=True)
    with Chem.SDWriter(str(path)) as writer:writer.write(mol)
    report=dict(backend='RDKit external optimizer, not the native benchmark engine',forcefield=forcefield,seed=seed,converged=status==0,initial_energy=initial,final_energy=energy,energy_unit='kcal/mol')
    path.with_name(path.name+'.optimization.json').write_text(json.dumps(report,indent=2));return report


def read_all(fmt,path):
    from openbabel import pybel
    from rdkit import Chem
    if fmt=='cml':
        from benchmarks.cml_io import read
        return [pybel.readstring('sdf',Chem.SDWriter.GetText(m)) for m in read(Path(path).read_text(encoding='utf-8-sig'))]
    if fmt=='inchi':
        mols=[]
        for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
            if not line.strip():continue
            mol=Chem.MolFromInchi(line.split()[0],removeHs=False)
            if mol is None:raise ValueError('Invalid InChI')
            mols.append(pybel.readstring('sdf',Chem.MolToMolBlock(mol)))
        return mols
    return list(pybel.readfile(fmt,str(path)))

def write_all(fmt,path,mols):
    from openbabel import pybel
    from rdkit import Chem
    if fmt in ['cml','inchi']:
        import io
        converted=[next(Chem.ForwardSDMolSupplier(io.BytesIO(m.write('sdf').encode()),removeHs=False)) for m in mols]
        if any(m is None for m in converted):raise ValueError('RDKit intermediate conversion failed')
        if fmt=='cml':
            from benchmarks.cml_io import write
            if len(converted)!=1:raise ValueError('CML route requires one molecule')
            text=write(converted[0])
        else:text='\n'.join(Chem.MolToInchi(m) for m in converted)+'\n'
        Path(path).write_text(text,encoding='utf-8');return
    if fmt in ['sdf','mol']:
        converted=[]
        from rdkit.Chem import rdDepictor
        for m in mols:
            if m.OBMol.GetDimension()==0:
                rd=Chem.MolFromSmiles(m.write('can').split()[0])
                if rd is None:raise ValueError('Cannot generate a stereo-preserving 2D depiction')
                rdDepictor.Compute2DCoords(rd);m=pybel.readstring('sdf',Chem.MolToMolBlock(rd))
            converted.append(m)
        mols=converted
    writer=pybel.Outputfile(fmt,str(path),overwrite=True)
    try:
        for m in mols:writer.write(m)
    finally:writer.close()
