import importlib.util,json,math,tempfile,unittest
from pathlib import Path
from comp_chem import compute_molecule,calculate,catalog
from comp_chem.api import engine_path
from comp_chem.contracts import validate_result
from comp_chem.descriptors import ring_count_variant

class Native(unittest.TestCase):
    def test_typed_native_values_and_failure_isolation(self):
        result=calculate([{'id':'a','smiles':'CCO'},{'id':'b','smiles':'bad smiles'},{'id':'c','smiles':'[Na+]'}],['formula','molecular_weight','gasteiger_atoms'],workers=1)
        self.assertEqual([r['id'] for r in result['records']],['a','b','c']);self.assertEqual(result['records'][1]['status'],'error')
        for row in result['records']:
            for v in row['descriptors']:validate_result(v)
        self.assertEqual(result['records'][0]['descriptors'][0]['value'],'C2H6O');self.assertIsNone(result['records'][2]['descriptors'][2]['value'])
    def test_geometry_is_not_generated_from_smiles(self):
        self.assertEqual(compute_molecule('CCO',['geometry.sasa'])['descriptors'][0]['status'],'unavailable')
    def test_native_ring_definition_is_explicit(self):
        r=ring_count_variant('C12C3C4C1C5C2C3C45');self.assertEqual(r['value'],5)
        spec=next(s for s in catalog()['descriptors'] if s['id']=='rings.total');self.assertIn('not SymmSSSR',spec['definition'])

@unittest.skipUnless(importlib.util.find_spec('rdkit'),'Optional RDKit reference provider unavailable')
class Reference(unittest.TestCase):
    def test_scalar_parity_on_independent_rdkit_definitions(self):
        from rdkit import Chem
        from rdkit.Chem import Crippen,rdMolDescriptors as RD
        for smiles in ['CCO','CC(=O)O','c1ccncc1','[NH4+]','C1CCCCC1','CC(C)CC','CC(=O)[O-]','CS(=O)(=O)C']:
            values={d['id']:d for d in compute_molecule(smiles,['crippen_logp','tpsa'])['descriptors']};mol=Chem.MolFromSmiles(smiles)
            self.assertAlmostEqual(values['crippen_logp']['value'],Crippen.MolLogP(mol),places=8, msg=smiles)
            self.assertAlmostEqual(values['tpsa']['value'],RD.CalcTPSA(mol,includeSandP=False),places=8,msg=smiles)
    def test_inchi_is_text_not_an_exception_and_components_have_ids(self):
        r=compute_molecule('CCO',['InChI','HBD','WHIM'],backend='rdkit');d={v['id']:v for v in r['descriptors']}
        self.assertTrue(d['InChI']['value'].startswith('InChI=1S/'));self.assertEqual(d['HBD']['value_type'],'integer');self.assertIsNone(d['WHIM']['value'])
        for field in d.values():validate_result(field)
    def test_all_vector_families_on_supplied_3d_and_indexed_access(self):
        from rdkit import Chem
        from rdkit.Chem import AllChem,rdMolDescriptors as RD
        mol=Chem.AddHs(Chem.MolFromSmiles('CCO'));p=AllChem.ETKDGv3();p.randomSeed=42;self.assertEqual(AllChem.EmbedMolecule(mol,p),0)
        with tempfile.TemporaryDirectory() as folder:
            file=Path(folder)/'ethanol.sdf'
            with Chem.SDWriter(str(file)) as w:w.write(mol)
            r=compute_molecule(file=file,descriptors=['WHIM','GETAWAY','RDF','MORSE','AUTOCORR2D','AUTOCORR3D','BCUT2D','WHIM_0'],backend='rdkit');d={v['id']:v for v in r['descriptors']}
            for name,count in [('WHIM',114),('GETAWAY',273),('RDF',210),('MORSE',224),('AUTOCORR2D',192),('AUTOCORR3D',80),('BCUT2D',8)]:
                self.assertEqual(d[name]['status'],'available',(name,d[name]));self.assertEqual(len(d[name]['value']),count);validate_result(d[name])
            supplied=Chem.SDMolSupplier(str(file),removeHs=False)[0]
            self.assertEqual(d['WHIM_0']['value'],d['WHIM']['value'][0]);self.assertEqual(d['RDF']['value'],list(RD.CalcRDF(supplied)))
    def test_2d_file_is_not_treated_as_3d_by_native(self):
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
        mol=Chem.MolFromSmiles('CCO');rdDepictor.Compute2DCoords(mol)
        with tempfile.TemporaryDirectory() as folder:
            file=Path(folder)/'twoD.SDF'
            with Chem.SDWriter(str(file)) as w:w.write(mol)
            r=compute_molecule(file=file,descriptors=['formula','geometry.radius_of_gyration'])['descriptors'];self.assertEqual(r[0]['status'],'available');self.assertEqual(r[1]['status'],'unavailable')
    def test_cube_ring_difference_is_a_definition_difference(self):
        self.assertEqual(ring_count_variant('C12C3C4C1C5C2C3C45',backend='rdkit')['value'],6)
    def test_database_access_is_offline_by_default(self):
        from unittest.mock import patch
        from comp_chem.providers import properties
        with tempfile.TemporaryDirectory() as folder,patch('urllib.request.urlopen',side_effect=AssertionError('Network must not run')):
            with self.assertRaisesRegex(RuntimeError,'NetworkDisabled'):properties('2244',cache=folder)
if __name__=='__main__':unittest.main()
