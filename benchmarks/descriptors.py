"""Calculated descriptor families with explicit methods, units and availability.
External RDKit descriptors are labelled as such; these are not native Rust APIs.
"""
from __future__ import annotations
import math,json,csv,functools
from pathlib import Path
import numpy as np
from rdkit import Chem,rdBase,RDConfig
from rdkit.Chem import ChemicalFeatures,Descriptors,rdMolDescriptors as RD,Crippen,AllChem,BRICS,Recap,rdChemReactions,rdFingerprintGenerator
from rdkit.Chem.EState import EStateIndices
from benchmarks.properties import value,missing

def checked(fn,unit='',method='RDKit'):
    try:
        v=fn()
        if isinstance(v,np.ndarray):v=v.tolist()
        if isinstance(v,np.generic):v=v.item()
        if isinstance(v,(tuple,list)):v=[x.item() if isinstance(x,np.generic) else x for x in v]
        if isinstance(v,(int,float)) and not math.isfinite(v):raise ValueError('nonfinite result')
        if isinstance(v,list) and any(isinstance(x,(int,float)) and not math.isfinite(x) for x in v):raise ValueError('nonfinite descriptor vector')
        return value(v,unit,method)
    except Exception as exc:return missing(f'{type(exc).__name__}: {exc}',method)

def hosoya(mol,max_nodes=28):
    n=mol.GetNumAtoms()
    if n>max_nodes:raise ValueError('Exact matching-count graph budget exceeded (28 heavy atoms)')
    adjacency=[{a.GetIdx() for a in mol.GetAtomWithIdx(i).GetNeighbors()} for i in range(n)];visits=0
    @functools.lru_cache(maxsize=500000)
    def count(mask):
        nonlocal visits
        visits+=1
        if visits>500000:raise ValueError('Hosoya recursion budget exceeded')
        if mask==0:return 1
        i=(mask&-mask).bit_length()-1;without=mask&~(1<<i)
        return count(without)+sum(count(without&~(1<<j)) for j in adjacency[i] if without&(1<<j))
    return count((1<<n)-1)

FUNCTIONAL={'carboxylic_acid':'[CX3](=O)[OX2H1]','carboxylate':'[CX3](=O)[O-]','ester':'[CX3](=O)[OX2][#6]','amide':'[CX3](=O)[NX3]','alcohol':'[OX2H][CX4]','phenol':'[OX2H]c','amine':'[NX3;!$(N-C=O)]','nitrile':'[CX2]#N','ketone':'[#6][CX3](=O)[#6]','aldehyde':'[CX3H1](=O)[#6]','nitro':'[N+](=O)[O-]','sulfone':'[SX4](=O)(=O)','thiol':'[SX2H]','benzene_ring':'c1ccccc1'}

def molecule(mol,qm_report=None):
    mol=Chem.Mol(mol);Chem.SanitizeMol(mol)
    if mol.GetNumHeavyAtoms()>512:raise ValueError('Molecular descriptor budget is 512 heavy atoms; use the complex/contact operation for proteins')
    heavy=Chem.RemoveHs(mol);Chem.AssignStereochemistry(heavy,cleanIt=True,force=True);method='RDKit '+rdBase.rdkitVersion;results={}
    for name,fn in Descriptors._descList:results[name]=checked(lambda fn=fn:float(fn(heavy)),method=method)
    for key in ['MolWt','ExactMolWt','HeavyAtomMolWt']:results[key]['unit']='Da'
    results['TPSA']['unit']='angstrom^2'
    results['identifiers']=value(dict(canonical_isomeric_smiles=Chem.MolToSmiles(heavy,isomericSmiles=True),inchi=Chem.MolToInchi(heavy),inchikey=Chem.MolToInchiKey(heavy),formula=RD.CalcMolFormula(heavy)),method=method)
    results['bond_count']=value(dict(heavy_graph=heavy.GetNumBonds(),explicit_H_graph=Chem.AddHs(heavy).GetNumBonds()),method='graph edges, H convention recorded')
    potential=Chem.FindPotentialStereo(heavy)
    results['stereo_count']=value(dict(defined_atoms=sum(str(i.type)=='Atom_Tetrahedral' and str(i.specified)=='Specified' for i in potential),undefined_atoms=sum(str(i.type)=='Atom_Tetrahedral' and str(i.specified)!='Specified' for i in potential),defined_double_bonds=sum(str(i.type)=='Bond_Double' and str(i.specified)=='Specified' for i in potential),undefined_double_bonds=sum(str(i.type)=='Bond_Double' and str(i.specified)!='Specified' for i in potential)),method=method+' potential stereo perception')
    def tautomers():
        from rdkit.Chem.MolStandardize import rdMolStandardize
        enum=rdMolStandardize.TautomerEnumerator();enum.SetMaxTautomers(1000);enum.SetMaxTransforms(1000);r=enum.Enumerate(heavy)
        return dict(count=len(r),enumeration_status=str(r.status),max_tautomers=1000,max_transforms=1000,complete=str(r.status)=='Completed')
    results['tautomer_count']=checked(tautomers,method=method+' bounded canonical tautomer rules; not all chemical protonation states')
    try:
        from openbabel import openbabel as ob
        results['atomic_electronegativity']=value([dict(atom=i,element=a.GetSymbol(),Pauling=ob.GetElectroNeg(a.GetAtomicNum()) or None,Allred_Rochow=ob.GetAllredRochowElectroNeg(a.GetAtomicNum()) or None) for i,a in enumerate(heavy.GetAtoms())],method='Open Babel elemental tables; distinct scales, no inferred atom-state correction')
    except ImportError:results['atomic_electronegativity']=missing('Open Babel elemental tables unavailable')
    results['element_counts']=value({el:sum(a.GetSymbol()==el for a in Chem.AddHs(heavy).GetAtoms()) for el in sorted({a.GetSymbol() for a in Chem.AddHs(heavy).GetAtoms()})},method='explicit-H element counts')
    results['multiple_bond_count']=value(sum(b.GetBondTypeAsDouble() in (2.,3.) for b in heavy.GetBonds()),method='nonaromatic double/triple count')
    results['atom_descriptors']=value([dict(index=a.GetIdx(),element=a.GetSymbol(),degree=a.GetDegree(),valence=a.GetTotalValence(),formal_charge=a.GetFormalCharge(),aromatic=a.GetIsAromatic(),isotope=a.GetIsotope()) for a in heavy.GetAtoms()],method=method)
    results['EState_atom_indices']=checked(lambda:list(EStateIndices(heavy)),method=method)
    explicit=Chem.AddHs(mol,addCoords=mol.GetNumConformers()>0)
    def charges():
        AllChem.ComputeGasteigerCharges(explicit,nIter=12,throwOnParamFailure=True);q=[float(a.GetProp('_GasteigerCharge')) for a in explicit.GetAtoms()]
        if not all(math.isfinite(x) for x in q):raise ValueError('Unsupported Gasteiger type')
        return q
    results['Gasteiger_atom_charges']=checked(charges,'e',method+' PEOE, explicit H')
    graph=Chem.RemoveAllHs(mol);dist=Chem.GetDistanceMatrix(graph);n=graph.GetNumAtoms()
    results['Wiener']=checked(lambda:float(dist.sum()/2) if len(Chem.GetMolFrags(graph))==1 else (_ for _ in ()).throw(ValueError('Disconnected graph')),method='sum unordered heavy-atom shortest paths')
    results['Randic']=checked(lambda:sum(1/math.sqrt(b.GetBeginAtom().GetDegree()*b.GetEndAtom().GetDegree()) for b in graph.GetBonds()),method='heavy graph connectivity index order 1')
    results['Hosoya_Z']=checked(lambda:hosoya(graph),method='exact graph matching count, includes empty matching')
    results['BCUT2D']=checked(lambda:list(RD.BCUT2D(heavy)),method=method)
    results['AUTOCORR2D']=checked(lambda:list(RD.CalcAUTOCORR2D(heavy)),method=method+' native vector ordering; not every ATS/GATS variant')
    results['MolMR']=checked(lambda:Crippen.MolMR(heavy),'cm^3/mol',method+' Crippen molar refractivity')
    results['functional_groups']=value({k:len(heavy.GetSubstructMatches(Chem.MolFromSmarts(s))) for k,s in FUNCTIONAL.items()},method='explicit bounded SMARTS rules; overlapping matches permitted')
    results['BRICS_fragments']=checked(lambda:sorted(BRICS.BRICSDecompose(heavy)),method=method+' BRICS; fragments, not a synthesis route')
    fragments=sorted(BRICS.BRICSDecompose(heavy));import hashlib
    bits=sorted({int.from_bytes(hashlib.sha256(f.encode()).digest()[:8],'big')%2048 for f in fragments});results['retrosynthetic_fingerprint']=value(dict(size=2048,on_bits=bits),'','custom SHA-256 hashed BRICS fragments; not a route-prediction model')
    results['RECAP_fragments']=checked(lambda:sorted(Recap.RecapDecompose(heavy).GetLeaves()),method=method+' RECAP')
    def synthetic_score():
        from rdkit.Contrib.SA_Score import sascorer
        return float(sascorer.calculateScore(heavy))
    results['SA_score']=checked(synthetic_score,method=method+' Ertl/Schuffenhauer SA score; model heuristic')
    results['strategic_BRICS_bonds']=value([dict(atoms=list(pair),labels=list(labels)) for pair,labels in BRICS.FindBRICSBonds(heavy)],method='BRICS cleavable bonds; not optimal retrosynthesis')
    try:
        factory=ChemicalFeatures.BuildFeatureFactory(str(Path(RDConfig.RDDataDir)/'BaseFeatures.fdef'));features=factory.GetFeaturesForMol(heavy);results['pharmacophore_features']=value([dict(family=f.GetFamily(),type=f.GetType(),atom_ids=list(f.GetAtomIds())) for f in features],method=method+' BaseFeatures.fdef')
    except Exception as exc:results['pharmacophore_features']=missing(str(exc))
    from rdkit.Chem.Pharm2D import Gobbi_Pharm2D,Generate
    results['pharmacophore_fingerprint']=checked(lambda:list(Generate.Gen2DFingerprint(heavy,Gobbi_Pharm2D.factory).GetOnBits()),method=method+' Gobbi 2D pharmacophore sparse bit indices')
    geometry=mol.GetNumConformers()>0 and mol.GetConformer().Is3D()
    families={'WHIM':RD.CalcWHIM,'GETAWAY':RD.CalcGETAWAY,'3D_MoRSE':RD.CalcMORSE,'RDF':RD.CalcRDF,'AUTOCORR3D':RD.CalcAUTOCORR3D,'PMI1':RD.CalcPMI1,'PMI2':RD.CalcPMI2,'PMI3':RD.CalcPMI3,'NPR1':RD.CalcNPR1,'NPR2':RD.CalcNPR2,'RadiusOfGyration':RD.CalcRadiusOfGyration,'Asphericity':RD.CalcAsphericity,'Eccentricity':RD.CalcEccentricity,'InertialShapeFactor':RD.CalcInertialShapeFactor,'SpherocityIndex':RD.CalcSpherocityIndex}
    for name,fn in families.items():results[name]=checked(lambda fn=fn:fn(explicit),method=method+' supplied 3D conformer') if geometry else missing('Requires supplied 3D coordinates')
    if geometry:
        from rdkit.Chem import rdFreeSASA
        radii=[Chem.GetPeriodicTable().GetRvdw(a.GetAtomicNum()) for a in explicit.GetAtoms()];opts=rdFreeSASA.SASAOpts();opts.probeRadius=1.4
        results['SASA']=checked(lambda:rdFreeSASA.CalcSASA(explicit,radii,opts=opts),'angstrom^2',method+' FreeSASA; RDKit elemental vdW radii, probe 1.4 A')
        results['molecular_volume']=checked(lambda:AllChem.ComputeMolVolume(explicit,gridSpacing=.2,boxMargin=2.0),'angstrom^3',method+' grid spacing .2 A')
        if results['Gasteiger_atom_charges']['status']=='available':
            xyz=np.asarray(explicit.GetConformer().GetPositions());origin=xyz.mean(axis=0);q=np.array(results['Gasteiger_atom_charges']['value']);mu=(q[:,None]*(xyz-origin)).sum(axis=0)*4.803204712
            results['partial_charge_dipole']=value(dict(vector=mu.tolist(),magnitude=float(np.linalg.norm(mu)),origin_angstrom=origin.tolist(),total_charge=float(q.sum())),'debye','PEOE point charges; origin-dependent for ions, not a QM dipole')
    else:
        results['SASA']=missing('Requires 3D coordinates');results['molecular_volume']=missing('Requires 3D coordinates')
    lipinski={k:results[k]['value'] for k in ['MolWt','MolLogP','NumHDonors','NumHAcceptors'] if results[k]['status']=='available'}
    results['Lipinski']=value(dict(values=lipinski,violations=sum([lipinski.get('MolWt',math.inf)>500,lipinski.get('MolLogP',math.inf)>5,lipinski.get('NumHDonors',math.inf)>5,lipinski.get('NumHAcceptors',math.inf)>10])),'','rule-of-five screening heuristic; not a prediction of efficacy/safety')
    interpretation=[]
    if lipinski.get('MolLogP',0)>5:interpretation.append('Calculated Crippen LogP exceeds the rule-of-five cutoff; this is not an experimental solubility measurement.')
    if lipinski.get('MolWt',0)>500:interpretation.append('Molecular weight exceeds the rule-of-five cutoff; applicability depends on the compound class.')
    interpretation.append('Functional-group labels support qualitative hypotheses; they do not determine a spectrum, reaction rate or biological activity.')
    if qm_report:
        q=json.loads(Path(qm_report).read_text(encoding='utf-8-sig'))
        nuclei=q.get('atoms_bohr',[])
        if not geometry or len(nuclei)!=explicit.GetNumAtoms():raise ValueError('QM descriptors require matching explicit-H 3D geometry; formula alone is insufficient')
        xyz=np.asarray(explicit.GetConformer().GetPositions());qxyz=np.array([a['position'] for a in nuclei])*.529177210544
        if [int(a['Z']) for a in nuclei]!=[a.GetAtomicNum() for a in explicit.GetAtoms()] or np.max(np.abs(qxyz-xyz))>1e-3:raise ValueError('QM report atom order/geometry does not match molecule')
        if sum(int(a['Z']) for a in nuclei)-q['electrons']!=Chem.GetFormalCharge(explicit):raise ValueError('QM charge state does not match molecule')
        energies=q['orbital_energies_hartree'];occupations=q['occupations'];occupied=[i for i,n in enumerate(occupations) if n>0];virtual=[i for i,n in enumerate(occupations) if n==0]
        if occupied and virtual:results['RHF_frontier_orbitals']=value(dict(HOMO=energies[max(occupied)],LUMO=energies[min(virtual)],gap=energies[min(virtual)]-energies[max(occupied)]),'hartree','imported RHF orbital energies; gap is not an optical excitation',source=dict(file=str(qm_report),basis=q.get('basis')))
    return dict(entity='molecule',entity_id=Chem.MolToInchiKey(heavy),backend=method,descriptors=results,interpretation=interpretation)

def reaction(smiles):
    rxn=rdChemReactions.ReactionFromSmarts(smiles,useSmiles=True)
    if rxn is None:raise ValueError('Invalid reaction SMILES')
    rxn.Initialize();diff=rdChemReactions.CreateDifferenceFingerprintForReaction(rxn);struct=rdChemReactions.CreateStructuralFingerprintForReaction(rxn)
    reactants=[Chem.Mol(m) for m in rxn.GetReactants()];products=[Chem.Mol(m) for m in rxn.GetProducts()]
    for m in reactants+products:Chem.SanitizeMol(m)
    def mapped_bonds(mols):
        result={}
        for m in mols:
            for b in m.GetBonds():
                a,c=b.GetBeginAtom().GetAtomMapNum(),b.GetEndAtom().GetAtomMapNum()
                if a and c:result[tuple(sorted((a,c)))]=b.GetBondTypeAsDouble()
        return result
    def atom_maps(mols):return [a.GetAtomMapNum() for m in mols for a in m.GetAtoms() if a.GetAtomMapNum()]
    left,right=atom_maps(reactants),atom_maps(products)
    if len(left)!=len(set(left)) or len(right)!=len(set(right)):raise ValueError('Duplicate atom map IDs on a reaction side')
    a,b=mapped_bonds(reactants),mapped_bonds(products);changes=[dict(atom_maps=list(k),reactant_order=a.get(k,0),product_order=b.get(k,0)) for k in sorted(set(a)|set(b)) if a.get(k)!=b.get(k)]
    delta={}
    for sign,side in [(-1,reactants),(1,products)]:
        for m in side:
            for atom in Chem.AddHs(m).GetAtoms():delta[atom.GetSymbol()]=delta.get(atom.GetSymbol(),0)+sign
    return dict(entity='reaction',entity_id='reaction:'+rdChemReactions.ReactionToSmiles(rxn),descriptors=dict(reaction_smarts=value(rdChemReactions.ReactionToSmarts(rxn),method='RDKit parsed reaction SMILES'),difference_fingerprint=value(diff.GetNonzeroElements(),method='RDKit reaction difference sparse vector'),structural_fingerprint=value(list(struct.GetOnBits()),method='RDKit reaction structural fingerprint bit indices'),mapped_bond_changes=value(changes,method='atom-mapped bond-order differences, CGR-like edge records') if left and right else missing('Atom mapping required; no mapping is invented'),element_balance=value(delta,method='products minus reactants; omitted reagents may make it unbalanced'),activation_energy=missing('Requires transition-state calculation or sourced kinetic data'),reaction_enthalpy=missing('Requires state-specific enthalpies with stoichiometry/conditions'),reaction_gibbs=missing('Requires state-specific Gibbs energies with stoichiometry/conditions')),interpretation=['Difference fingerprints and mapped bond changes describe a transformation; they do not establish a mechanism or activation barrier.'])

def spectrum(path,axis_unit,intensity_unit,kind='generic',provenance=None,concentration_molar=None,path_cm=None):
    with open(path,newline='',encoding='utf-8-sig') as f:rows=list(csv.DictReader(f))
    x=np.array([float(r['x']) for r in rows]);y=np.array([float(r['intensity']) for r in rows])
    if len(x)<3 or not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):raise ValueError('Need at least three finite spectral samples')
    order=np.argsort(x);x=x[order];y=y[order]
    if np.any(np.diff(x)<=0):raise ValueError('Spectrum axis must have distinct coordinates')
    from scipy.signal import find_peaks,peak_widths
    ids,_=find_peaks(y);ids=sorted(ids,key=lambda i:y[i],reverse=True);widths=peak_widths(y,ids,rel_height=.5) if ids else None
    peaks=[]
    for j,i in enumerate(ids):
        left=float(np.interp(widths[2][j],np.arange(len(x)),x));right=float(np.interp(widths[3][j],np.arange(len(x)),x));peaks.append(dict(position=float(x[i]),intensity=float(y[i]),fwhm=right-left))
    integral=float(np.trapezoid(y,x));centroid=float(np.trapezoid(y*x,x)/integral) if integral!=0 else None
    import hashlib
    result=dict(entity='spectrum',entity_id='sha256:'+hashlib.sha256(Path(path).read_bytes()).hexdigest(),kind=kind,axis_unit=axis_unit,intensity_unit=intensity_unit,provenance=provenance or dict(file=str(path),origin='supplied data; generated or experimental status unspecified'),descriptors=dict(global_maximum=value(dict(position=float(x[np.argmax(y)]),intensity=float(y.max())),axis_unit,'sample maximum'),peaks=value(peaks,axis_unit,'SciPy local maxima/FWHM; no baseline correction'),integrated_intensity=value(integral,f'{intensity_unit}*{axis_unit}','trapezoidal integration'),centroid=value(centroid,axis_unit,'intensity-weighted coordinate'),extinction_coefficient=missing('Requires calibrated absorbance, concentration and optical path length'),nmr_J=missing('Requires assigned multiplets and spectrometer frequency'),relaxation_times=missing('Requires time-dependent acquisition/fit')),interpretation=['Features describe supplied spectral samples. No spectrum is synthesized from chemical-class labels or an RHF HOMO-LUMO gap.'])
    if concentration_molar is not None or path_cm is not None:
        if concentration_molar is None or path_cm is None or concentration_molar<=0 or path_cm<=0 or not math.isfinite(concentration_molar*path_cm):raise ValueError('Beer-Lambert requires positive concentration and path length')
        if kind!='uvvis' or intensity_unit not in ['absorbance','OD','A']:raise ValueError('Extinction coefficient requires calibrated UV-Vis absorbance, not arbitrary intensity/transmission')
        result['descriptors']['extinction_coefficient']=value(float(y.max()/(concentration_molar*path_cm)),'L mol^-1 cm^-1','Beer-Lambert A/(c*l); supplied calibration and baseline assumed',conditions=dict(concentration_molar=concentration_molar,path_cm=path_cm))
    return result


def complex_descriptors(receptor,ligand):
    rec=Chem.MolFromPDBFile(str(receptor),sanitize=False,removeHs=True,proximityBonding=False)
    if rec is None or not ligand.GetNumConformers():raise ValueError('Complex descriptors require receptor/ligand coordinates in the same frame')
    lig=Chem.RemoveHs(Chem.Mol(ligand));heavy_rec=[a.GetIdx() for a in rec.GetAtoms() if a.GetAtomicNum()>1];r=np.asarray(rec.GetConformer().GetPositions())[heavy_rec];l=np.asarray(lig.GetConformer().GetPositions())
    from scipy.spatial import cKDTree
    tree=cKDTree(r);dist,idx=tree.query(l);contacts=[]
    for i,ids in enumerate(tree.query_ball_point(l,4.0)):
        for j in ids:
            atom=rec.GetAtomWithIdx(heavy_rec[j]);info=atom.GetPDBResidueInfo();contacts.append(dict(ligand_atom=i,receptor_atom=heavy_rec[j],distance=float(np.linalg.norm(l[i]-r[j])),residue=dict(chain=info.GetChainId(),number=info.GetResidueNumber(),name=info.GetResidueName().strip()) if info else None))
    return dict(entity='complex',descriptors=dict(minimum_heavy_distance=value(float(dist.min()),'angstrom','receptor-frame heavy atoms'),contacts_4A=value(contacts,'angstrom','geometric proximity; not assigned hydrogen bonds or binding energy'),ligand_heavy_atoms=value(lig.GetNumAtoms()),receptor_heavy_atoms=value(len(heavy_rec))),interpretation=['Geometric contacts do not establish binding affinity. No receptor alignment or energy conversion is applied.'])
