"""Fixed preparation protocol. No experimental ligand coordinates enter DG."""
from __future__ import annotations
import io,json,math,random,os
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
WATERS={'HOH','WAT','DOD','H2O'}
POLYMERS=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HID HIE HIP CYX ASH GLH LYN ACE NME NH2 A C G U DA DC DG DT'.split())
# Conservative native UFF domain; metals are retained in files and then skipped.
UFF_ELEMENTS={1,5,6,7,8,9,11,12,14,15,16,17,20,26,30,35,53}
class PreparationError(RuntimeError):pass
class UnsupportedChemistry(PreparationError):pass

def read_molecule(path):
    path=Path(path);ext=path.suffix.lower()
    if ext=='.sdf':
        mols=list(Chem.SDMolSupplier(str(path),removeHs=False))
        if len(mols)!=1 or mols[0] is None:raise PreparationError('Expected exactly one valid SDF molecule')
        mol=mols[0]
    elif ext=='.mol2':mol=Chem.MolFromMol2File(str(path),removeHs=False)
    elif ext=='.pdb':mol=Chem.MolFromPDBFile(str(path),removeHs=False)
    else:raise PreparationError(f'Unsupported molecule input {ext}')
    if mol is None:raise PreparationError('RDKit could not read molecule')
    if any(a.HasQuery() for a in mol.GetAtoms()) or any(b.HasQuery() for b in mol.GetBonds()):raise PreparationError('Query atoms/bonds are not a concrete molecule; supply the paired MOL2 or a validated concrete structure')
    Chem.SanitizeMol(mol);Chem.AssignStereochemistry(mol,cleanIt=True,force=True)
    return mol

def ligand_input(reference,canonical_tautomer=True):
    mol=Chem.RemoveHs(Chem.Mol(reference));mol.RemoveAllConformers()
    for atom in mol.GetAtoms():atom.SetAtomMapNum(0)
    before=Chem.MolToSmiles(mol,isomericSmiles=True)
    if canonical_tautomer:
        enum=rdMolStandardize.TautomerEnumerator();enum.SetRemoveSp3Stereo(False);enum.SetRemoveBondStereo(False)
        mol=enum.Canonicalize(mol)
    # RDKit adds valence hydrogens for the supplied formal-charge state. This
    # is not a pKa predictor and must not be described as ligand pH titration.
    smiles=Chem.MolToSmiles(mol,isomericSmiles=True)
    params=Chem.SmilesParserParams();params.removeHs=False
    concrete=Chem.MolFromSmiles(smiles,params)
    if concrete is None:raise PreparationError('Canonical tautomer cannot be serialized as a valid concrete isomeric SMILES')
    model=Chem.AddHs(concrete)
    if any(a.GetNumRadicalElectrons() for a in model.GetAtoms()):raise UnsupportedChemistry('radical ligand unsupported by native preparation')
    return smiles,model,dict(input_isomeric_smiles=before,prepared_isomeric_smiles=smiles,tautomer_changed=before!=smiles,ligand_protonation='RDKit valence H; supplied formal-charge state, no pKa titration')

def pdb_records(text,remove_all_heterogens=False):
    records=[];first_model=False;closed=False
    for line in text.splitlines():
        if line.startswith('MODEL'):
            if first_model:break
            first_model=True
        if line.startswith('ENDMDL'):break
        if line.startswith(('ATOM  ','HETATM')):
            if len(line)<54:raise PreparationError('Short PDB coordinate record')
            if line[16:17] not in (' ','A'):continue
            if line[17:20].strip() in WATERS:continue
            if remove_all_heterogens and (line.startswith('HETATM') or line[17:20].strip() not in POLYMERS):continue
            records.append(line[:16]+' '+line[17:])
    return records

def prepare_receptor(source,dest,ph,seed,remove_all_heterogens=False):
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile
    from openmm import unit
    random.seed(seed);np.random.seed(seed);os.environ['OPENMM_CPU_THREADS']='1'
    records=pdb_records(Path(source).read_text(),remove_all_heterogens)
    if not records:raise PreparationError('Empty receptor after water/heterogen policy')
    original='\n'.join(records)+'\nEND\n';warnings=[];status='pdbfixer_hydrogens'
    try:
        original_polymer_h=sum(l.startswith('ATOM  ') and l[17:20].strip() in POLYMERS and (l[76:78].strip() in ['H','D'] or (not l[76:78].strip() and l[12:16].strip().lstrip('0123456789').startswith('H'))) for l in records)
        polymer=[l for l in records if l.startswith('ATOM  ') and not (l[17:20].strip() in POLYMERS and (l[76:78].strip() in ['H','D'] or (not l[76:78].strip() and l[12:16].strip().lstrip('0123456789').startswith('H'))))]
        protein_only='\n'.join(polymer)+'\nEND\n'
        fixer=PDBFixer(pdbfile=io.StringIO(protein_only));fixer.findMissingResidues();fixer.missingResidues={}
        fixer.findMissingAtoms();fixer.addMissingAtoms(seed=seed);fixer.addMissingHydrogens(ph)
        buffer=io.StringIO();PDBFile.writeFile(fixer.topology,fixer.positions,buffer,keepIds=True);fixed=buffer.getvalue()
        # Fix standard polymer separately: PDBFixer can otherwise duplicate H
        # on nonstandard components. Preserve cofactors byte-for-byte except
        # atom serials, and reconstruct original CONECT with the new serials.
        fixed_records=[l for l in fixed.splitlines() if l.startswith(('ATOM  ','HETATM'))]
        heterogens=[l for l in records if l.startswith('HETATM')]
        if heterogens:warnings.append('Cofactors/metals preserved in their supplied protonation state; only polymer H repaired')
        merged=fixed_records+heterogens;renumbered=[];identity_to_serial={}
        for i,l in enumerate(merged,1):
            if i>99999:raise PreparationError('PDB atom serial limit exceeded')
            key=(l[12:16],l[17:27])
            if key in identity_to_serial:raise PreparationError('Duplicate atom identity in prepared receptor')
            identity_to_serial[key]=i;renumbered.append(l[:6]+f'{i:5d}'+l[11:])
        old_to_new={int(l[6:11]):identity_to_serial[(l[12:16],l[17:27])] for l in records if (l[12:16],l[17:27]) in identity_to_serial}
        connects=[]
        for l in Path(source).read_text().splitlines():
            if l.startswith('CONECT'):
                serials=[int(l[j:j+5]) for j in range(6,len(l),5) if l[j:j+5].strip()]
                if serials and serials[0] in old_to_new:
                    mapped=[old_to_new[x] for x in serials if x in old_to_new]
                    if len(mapped)>1:connects.append('CONECT'+''.join(f'{x:5d}' for x in mapped))
        fixed='\n'.join(renumbered+connects)+'\nEND\n'
    except Exception as exc:
        # Required fallback: retain the actual original structure, explicitly
        # flag incomplete protonation. This never counts as a fully prepared case.
        fixed=original;warnings.append(f'PDBFixer failed; original retained: {type(exc).__name__}: {exc}');status='fallback_original_unprotonated'
    Path(dest).write_text(fixed)
    return dict(receptor_preparation=status,existing_polymer_h_policy='remove existing polymer H then re-add at requested pH; cofactor H unchanged; fallback restores original',ph=ph,water_policy='removed',heterogen_policy='remove_all' if remove_all_heterogens else 'preserve_cofactors_and_metals',warnings=warnings)

def receptor_graph(path,center,box_size):
    # RDKit's PDB residue templates retain standard amino-acid bond orders;
    # no carbon-radius fallback is allowed for unknown element types.
    mol=Chem.MolFromPDBFile(str(path),removeHs=False,sanitize=False)
    if mol is None:raise PreparationError('Prepared receptor cannot be parsed')
    warnings=[]
    unknown=sorted({a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() not in UFF_ELEMENTS})
    if unknown:raise UnsupportedChemistry('No native UFF receptor parameterization for retained element(s): '+','.join(unknown))
    # Proximity bonding across crystallographic contacts or newly added H can
    # create impossible carbon valences. Use OpenMM polymer topology, retaining
    # supplied CONECT and only within-residue inferred cofactor bonds.
    from openmm.app import PDBFile
    pdb=PDBFile(str(path));oa=list(pdb.topology.atoms())
    def key_rd(a):
        info=a.GetPDBResidueInfo();return (info.GetChainId(),str(info.GetResidueNumber()),info.GetInsertionCode().strip(),info.GetResidueName().strip(),info.GetName().strip())
    lookup={key_rd(a):a.GetIdx() for a in mol.GetAtoms()}
    def key_omm(a):return (a.residue.chain.id,a.residue.id,a.residue.insertionCode.strip(),a.residue.name,a.name)
    index={a.index:lookup[key_omm(a)] for a in oa}
    allowed={tuple(sorted((index[b.atom1.index],index[b.atom2.index]))) for b in pdb.topology.bonds()}
    rw=Chem.RWMol(mol)
    for b in list(mol.GetBonds()):
        i,j=b.GetBeginAtomIdx(),b.GetEndAtomIdx();ai,aj=mol.GetAtomWithIdx(i).GetPDBResidueInfo(),mol.GetAtomWithIdx(j).GetPDBResidueInfo()
        within_hetero=ai.GetIsHeteroAtom() and aj.GetIsHeteroAtom() and (ai.GetChainId(),ai.GetResidueNumber(),ai.GetInsertionCode())==(aj.GetChainId(),aj.GetResidueNumber(),aj.GetInsertionCode())
        if tuple(sorted((i,j))) not in allowed and not within_hetero:rw.RemoveBond(i,j)
    for i,j in allowed:
        if rw.GetBondBetweenAtoms(i,j) is None:rw.AddBond(i,j,Chem.BondType.SINGLE)
    mol=rw.GetMol()
    # PDB coordinate records normally omit formal charges. Restore chemically
    # required polymer charge states from explicit connectivity after H repair;
    # otherwise tetra-coordinate N is spuriously rejected as neutral N(IV).
    charge_repairs=[]
    for atom in mol.GetAtoms():
        info=atom.GetPDBResidueInfo();name=info.GetName().strip();residue=info.GetResidueName().strip();order_sum=sum(b.GetBondTypeAsDouble() for b in atom.GetBonds())
        if atom.GetFormalCharge()==0 and atom.GetAtomicNum()==7 and not atom.GetIsAromatic() and abs(order_sum-4.0)<1e-6:
            atom.SetFormalCharge(1);charge_repairs.append(dict(atom=atom.GetIdx(),charge=1,rule='nonaromatic nitrogen valence four'))
        if atom.GetFormalCharge()==0 and atom.GetAtomicNum()==8 and abs(order_sum-1.0)<1e-6 and atom.GetDegree()==1 and not info.GetIsHeteroAtom() and (name=='OXT' or (residue=='ASP' and name in ['OD1','OD2']) or (residue=='GLU' and name in ['OE1','OE2'])):
            atom.SetFormalCharge(-1);charge_repairs.append(dict(atom=atom.GetIdx(),charge=-1,rule='unprotonated polymer carboxylate oxygen'))
    try:mol.UpdatePropertyCache(strict=False);Chem.SanitizeMol(mol)
    except Exception as exc:raise PreparationError(f'Receptor chemistry/sanitization failed after topology repair: {exc}')
    xyz=np.asarray(mol.GetConformer().GetPositions());center=np.asarray(center)
    # Exact cutoff crop: for every point in the box an atom farther than its
    # circumsphere radius + score cutoff (8 A) contributes exactly zero.
    core=set(np.flatnonzero(np.linalg.norm(xyz-center,axis=1)<=math.sqrt(3)*box_size/2+8.0+1e-6).tolist());halo=set(core)
    for _ in range(2):halo.update(n.GetIdx() for i in list(halo) for n in mol.GetAtomWithIdx(i).GetNeighbors())
    keep=sorted(halo);mapping={j:i for i,j in enumerate(keep)}
    graph=dict(atoms=[dict(z=mol.GetAtomWithIdx(i).GetAtomicNum(),charge=mol.GetAtomWithIdx(i).GetFormalCharge(),aromatic=mol.GetAtomWithIdx(i).GetIsAromatic(),position=xyz[i].tolist()) for i in keep],bonds=[[mapping[b.GetBeginAtomIdx()],mapping[b.GetEndAtomIdx()],b.GetBondTypeAsDouble()] for b in mol.GetBonds() if b.GetBeginAtomIdx() in mapping and b.GetEndAtomIdx() in mapping])
    if not graph['atoms']:raise PreparationError('No receptor atoms near box')
    return graph,dict(formal_charge_repairs=charge_repairs,receptor_atoms_full=mol.GetNumAtoms(),receptor_atoms_scored=len(keep),crop='box circumsphere + 8 A cutoff + two bonded shells for atom typing; no in-range atom removed',warnings=warnings)

def pose_molecule(template,bridge,index):
    mol=Chem.Mol(template);atoms=bridge['atoms'];coords=bridge['poses'][index]['coordinates']
    if mol.GetNumAtoms()!=len(atoms):raise PreparationError('Native/RDKit atom count mismatch')
    for i,a in enumerate(atoms):
        atom=mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum()!=a['z'] or atom.GetFormalCharge()!=a['charge']:raise PreparationError(f'Native/RDKit atom identity mismatch at {i}')
    rb={(min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),b.GetBondTypeAsDouble()) for b in mol.GetBonds()}
    nb={(min(a,b),max(a,b),o) for a,b,o in bridge['bonds']}
    if rb!=nb:raise PreparationError('Native/RDKit bond mapping mismatch')
    mol.RemoveAllConformers();conf=Chem.Conformer(mol.GetNumAtoms())
    for i,p in enumerate(coords):conf.SetAtomPosition(i,tuple(p))
    mol.AddConformer(conf);return mol
