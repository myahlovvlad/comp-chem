"""Integration tests: independent metric expectations and chemical invariants."""
import unittest,tempfile,json,math,zipfile,csv,io
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from benchmarks.metrics import roc_auc,enrichment,rmsd
from benchmarks.datasets import extract,posebusters,ROOT
from benchmarks import descriptors,conversions
from benchmarks.preparation import prepare_receptor,receptor_graph,UnsupportedChemistry

def molecule(smiles):
    m=Chem.AddHs(Chem.MolFromSmiles(smiles));p=AllChem.ETKDGv3();p.randomSeed=42
    if AllChem.EmbedMolecule(m,p)!=0:raise AssertionError('Test fixture embedding failed')
    return m

def sdf(path,mol):
    with Chem.SDWriter(str(path)) as w:w.write(mol)

class Metrics(unittest.TestCase):
    def test_roc_and_enrichment_ties(self):
        self.assertEqual(roc_auc([1,1,0,0],[0,1,2,3]),1)
        self.assertEqual(roc_auc([1,1,0,0],[3,2,1,0]),0)
        self.assertEqual(roc_auc([1,0],[math.inf,math.inf]),.5)
        self.assertEqual(enrichment([1,0],[0,0],.01),1)
        self.assertEqual(enrichment([1]*10+[0]*90,list(range(100)),.05),10)
    def test_rmsd_never_aligns(self):
        a=molecule('CCO');b=Chem.Mol(a)
        for i in range(b.GetNumAtoms()):
            p=b.GetConformer().GetAtomPosition(i);b.GetConformer().SetAtomPosition(i,(p.x+3,p.y,p.z))
        self.assertAlmostEqual(rmsd(a,b),3,places=6)
    def test_heavy_rmsd_excludes_deuterium(self):
        a=molecule('[2H]CO');b=Chem.Mol(a)
        i=next(a.GetIdx() for a in b.GetAtoms() if a.GetIsotope()==2);p=b.GetConformer().GetAtomPosition(i);b.GetConformer().SetAtomPosition(i,(p.x+10,p.y,p.z))
        self.assertAlmostEqual(rmsd(a,b),0,places=8)
    def test_archive_traversal(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'bad.zip'
            with zipfile.ZipFile(p,'w') as z:z.writestr('../escape','not allowed')
            with self.assertRaises(ValueError):extract(p,Path(d)/'out')
    def test_fixed_308_ids_including_missing_inputs(self):
        cases=posebusters('target/does-not-exist');self.assertEqual(len(cases),308);self.assertEqual(len({c.key for c in cases}),308)

class Descriptors(unittest.TestCase):
    def test_molecule_known_formula_topology(self):
        r=descriptors.molecule(Chem.MolFromSmiles('CCO'))['descriptors'];self.assertEqual(r['identifiers']['value']['formula'],'C2H6O');self.assertAlmostEqual(r['MolWt']['value'],46.069,places=3);self.assertEqual(r['Wiener']['value'],4);self.assertEqual(r['Hosoya_Z']['value'],3);self.assertEqual(r['WHIM']['status'],'unavailable');self.assertAlmostEqual(sum(r['Gasteiger_atom_charges']['value']),0,places=10)
    def test_sasa_single_sphere_uses_nonzero_atomic_radius(self):
        m=Chem.MolFromSmiles('[He]');c=Chem.Conformer(1);c.Set3D(True);c.SetAtomPosition(0,(0,0,0));m.AddConformer(c);r=descriptors.molecule(m)['descriptors']['SASA'];radius=Chem.GetPeriodicTable().GetRvdw(2)+1.4;self.assertAlmostEqual(r['value'],4*math.pi*radius**2,places=5)
    def test_mapped_reaction_and_missing_energetics(self):
        r=descriptors.reaction('[CH3:1][OH:2]>>[CH2:1]=[O:2]')['descriptors'];self.assertEqual(r['mapped_bond_changes']['value'],[dict(atom_maps=[1,2],reactant_order=1.,product_order=2.)]);self.assertEqual(r['activation_energy']['status'],'unavailable')
        with self.assertRaises(ValueError):descriptors.reaction('[CH3:1][OH:1]>>[CH2:1]=[O:2]')
    def test_gaussian_spectrum(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'spectrum.csv'
            with p.open('w',newline='') as f:
                w=csv.writer(f);w.writerow(['x','intensity']);w.writerows((x,math.exp(-.5*((x-500)/10)**2)) for x in np.linspace(400,600,2001))
            r=descriptors.spectrum(p,'nm','absorbance','uvvis')['descriptors'];self.assertEqual(r['global_maximum']['value']['position'],500);self.assertAlmostEqual(r['peaks']['value'][0]['fwhm'],2*math.sqrt(2*math.log(2))*10,places=2);self.assertAlmostEqual(r['integrated_intensity']['value'],math.sqrt(2*math.pi)*10,places=4)
    def test_qm_mismatch_rejected(self):
        with self.assertRaises(ValueError):descriptors.molecule(molecule('CCO'),ROOT/'reference/qm/fields-sto3g.json')

class Conversions(unittest.TestCase):
    def test_stereo_isotope_and_properties_roundtrip(self):
        for smiles in ['C[C@H](O)C(=O)O','[2H]C([H])([H])O','F/C=C/F','c1ccccc1']:
            with self.subTest(smiles=smiles),tempfile.TemporaryDirectory() as d:
                root=Path(d);m=molecule(smiles);m.SetProp('original_label','preserve me');source=root/'in.sdf';sdf(source,m)
                for fmt in ['mol2','cml','inchi','smi']:
                    dest=root/('out.'+fmt);report=conversions.convert(source,dest,allow_loss=fmt!='cml')
                    if fmt=='mol2' and '[2H]' in smiles:
                        self.assertFalse(report['identity_checks'][0]['identity_preserved']);self.assertTrue(report['declared_losses']);continue
                    back=root/(fmt+'-back.sdf');conversions.convert(dest,back);out=Chem.SDMolSupplier(str(back),removeHs=False)[0];self.assertIsNotNone(out);self.assertEqual(Chem.MolToSmiles(Chem.RemoveHs(m)),Chem.MolToSmiles(Chem.RemoveHs(out)))
                    if fmt=='cml':self.assertEqual(out.GetProp('original_label'),'preserve me')
    def test_loss_requires_explicit_flag_and_xyz_needs_3d(self):
        with tempfile.TemporaryDirectory() as d:
            source=Path(d)/'in.sdf';sdf(source,molecule('CCO'))
            with self.assertRaises(ValueError):conversions.convert(source,Path(d)/'out.xyz')
    def test_cml_entities_rejected(self):
        from benchmarks.cml_io import read
        with self.assertRaises(ValueError):read('<!DOCTYPE x [<!ENTITY y SYSTEM "file:///secret">]><cml/>')
    def test_native_pdbqt_template_mapping(self):
        source=ROOT/'target/workflow/ethanol/ligand.pdbqt'
        if not source.exists():self.skipTest('Run native workflow preparation to supply the integration fixture')
        with tempfile.TemporaryDirectory() as d:
            dest=Path(d)/'out.sdf'
            with self.assertRaises(ValueError):conversions.convert(source,dest)
            conversions.convert(source,dest,template='smiles:CCO');mol=Chem.SDMolSupplier(str(dest),removeHs=False)[0];self.assertEqual(mol.GetNumAtoms(),9);self.assertTrue(mol.HasProp('atom.dprop.pdbqt_charge'))

class Derived(unittest.TestCase):
    def test_turnover_units_and_zero_sites_rejected(self):
        from benchmarks.derived import catalysis
        r=catalysis(.002,.00001,100,'synthetic arithmetic fixture')['descriptors'];self.assertEqual(r['TON']['value'],200);self.assertEqual(r['TOF_average']['value'],2)
        with self.assertRaises(ValueError):catalysis(1,0,10,'fixture')
    def test_arrhenius_known_barrier(self):
        from benchmarks.derived import arrhenius
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'rates.json';p.write_text(json.dumps(dict(source='synthetic exact Arrhenius fixture',rate_unit='s^-1',measurements=[dict(temperature_K=t,rate_constant=1e10*math.exp(-50000/(8.31446261815324*t))) for t in [280,300,320,340]])))
            r=arrhenius(p)['descriptors'];self.assertAlmostEqual(r['activation_energy_Arrhenius']['value'],50,places=9);self.assertAlmostEqual(r['R_squared']['value'],1,places=12)
    def test_stoichiometric_energy_conversion(self):
        from benchmarks.derived import reaction_energetics
        with tempfile.TemporaryDirectory() as d:
            base=dict(entity_id='synthetic',coefficient=1,temperature_K=298.15,phase='gas',source='arithmetic fixture');p=Path(d)/'components.json';p.write_text(json.dumps(dict(reactants=[dict(base,enthalpy=1,unit='kcal/mol')],products=[dict(base,enthalpy=0,unit='kJ/mol')])));r=reaction_energetics(p)['descriptors'];self.assertAlmostEqual(r['delta_H_reaction']['value'],-4.184,places=12);self.assertEqual(r['delta_G_reaction']['status'],'unavailable')

class Contracts(unittest.TestCase):
    def test_observation_identity_and_conditions(self):
        from benchmarks.properties import import_observations
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'observations.json';p.write_text(json.dumps([dict(entity_id='right',descriptor='test',value=1,unit='kJ/mol',source='sourced fixture',conditions={'phase':'gas'})]))
            self.assertTrue(import_observations(p,'right')[0]['identity_verified'])
            with self.assertRaises(ValueError):import_observations(p,'wrong')
    def test_query_sdf_is_not_silently_treated_as_concrete(self):
        from benchmarks.preparation import read_molecule,PreparationError
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'query.sdf';m=Chem.MolFromSmarts('[C,N]');sdf(p,m)
            with self.assertRaises(PreparationError):read_molecule(p)
    def test_dudez_removes_ions_even_with_atom_record(self):
        from benchmarks.preparation import pdb_records
        text='ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C  \nATOM      2 ZN   ZN  A 400       0.000   0.000   0.000  1.00  0.00          Zn  \n'
        self.assertEqual(len(pdb_records(text,True)),1);self.assertEqual(len(pdb_records(text,False)),2)
    def test_scenario_and_descriptor_registries(self):
        scenarios=json.loads((ROOT/'docs/user-scenarios.json').read_text(encoding='utf-8'))['scenarios'];self.assertEqual(len({s['id'] for s in scenarios}),len(scenarios));self.assertTrue(all(bool(s['steps'])==(s['status']=='executable') for s in scenarios))
        entries=json.loads((ROOT/'docs/descriptor-registry.json').read_text(encoding='utf-8'))['entries'];self.assertEqual(len(entries),131);self.assertEqual(len({d['id'] for d in entries}),131)

class Receptor(unittest.TestCase):
    def test_polymer_protonation_preserves_metal_and_removes_water(self):
        source=ROOT/'reference/docking/181l.pdb'
        with tempfile.TemporaryDirectory() as d:
            inp=Path(d)/'source.pdb';out=Path(d)/'prepared.pdb';text='\n'.join(l for l in source.read_text().splitlines() if l.startswith(('ATOM  ','HETATM')))
            text+='\nHETATM99999 ZN    ZN Z 999       0.000   0.000   0.000  1.00  0.00          ZN  \nEND\n';inp.write_text(text);r=prepare_receptor(inp,out,7.4,42)
            saved=out.read_text();self.assertIn('ZN',saved);self.assertNotIn('HOH',saved);self.assertEqual(r['receptor_preparation'],'pdbfixer_hydrogens');self.assertTrue(any(l.startswith('ATOM') and l[76:78].strip()=='H' for l in saved.splitlines()))
            self.assertTrue(receptor_graph(out,[0,0,0],20)[0]['atoms'])
            copper=Path(d)/'unsupported.pdb';copper.write_text(saved.replace(' ZN ', ' CU ').replace('          ZN','          CU'))
            with self.assertRaises(UnsupportedChemistry):receptor_graph(copper,[0,0,0],20)
            again=Path(d)/'again.pdb';meta=prepare_receptor(out,again,7.4,42);self.assertEqual(meta['receptor_preparation'],'pdbfixer_hydrogens');self.assertIn('remove existing polymer H',meta['existing_polymer_h_policy']);self.assertEqual(sum(l.startswith('ATOM') and l[76:78].strip()=='H' for l in saved.splitlines()),sum(l.startswith('ATOM') and l[76:78].strip()=='H' for l in again.read_text().splitlines()))
class Provenance(unittest.TestCase):
    def test_unicode_cache_and_unavailable_annotations(self):
        import hashlib
        from unittest.mock import patch
        from benchmarks import properties
        with tempfile.TemporaryDirectory() as folder:
            url='https://example.invalid/property'
            payload={'value':'Температура, °C'}
            path=Path(folder)/(hashlib.sha256(url.encode()).hexdigest()+'.json')
            path.write_text(json.dumps(payload,ensure_ascii=False),encoding='utf-8')
            self.assertEqual(properties.fetch_json(url,folder),payload)
        record={'url':'https://example.invalid','retrieved_utc':'2026-11-02','data':{'PropertyTable':{'Properties':[{'CID':1}]}}}
        with patch.object(properties,'fetch_json',side_effect=[record,OSError('offline')]):
            result=properties.pubchem(1,namespace='cid')['properties']
        self.assertEqual(result['annotated_records']['status'],'unavailable')
        self.assertEqual(result['named_experimental_and_identifier_annotations']['status'],'unavailable')

if __name__=='__main__':unittest.main()
