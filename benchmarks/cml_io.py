"""RDKit CML writer plus strict read profile for wheels without XML plugins.
Standard atom/bond/coordinate arrays are interoperable. An embedded SDF record
retains stereo/properties for exact own-profile reads; conflicting arrays fail.
Generic CML with unsupported stereo annotations is rejected explicitly.
"""
import io,xml.etree.ElementTree as ET
from rdkit import Chem
NS='http://www.xml-cml.org/schema'
TAG='{'+NS+'}'
def write(mol):
    root=ET.fromstring(Chem.MolToCMLBlock(mol));m=root.find(TAG+'molecule');props=ET.SubElement(m,TAG+'propertyList');p=ET.SubElement(props,TAG+'property',{'title':'comp-chem exact SDF record'});scalar=ET.SubElement(p,TAG+'scalar');scalar.text=Chem.SDWriter.GetText(mol)
    return ET.tostring(root,encoding='unicode',xml_declaration=True)
def read(text):
    if '<!DOCTYPE' in text.upper() or '<!ENTITY' in text.upper():raise ValueError('CML DTD/entities disabled')
    root=ET.fromstring(text);nodes=[root] if root.tag.split('}')[-1]=='molecule' else list(root.iter(TAG+'molecule'));result=[]
    for node in nodes:
        atom_array=node.find(TAG+'atomArray');bond_array=node.find(TAG+'bondArray')
        if atom_array is None:raise ValueError('CML compact atom-array profile is unsupported; explicit atoms required')
        atoms=list(atom_array);ids={a.attrib['id']:i for i,a in enumerate(atoms)}
        if len(ids)!=len(atoms):raise ValueError('Duplicate CML atom IDs')
        prop=node.find(".//"+TAG+"property[@title='comp-chem exact SDF record']/"+TAG+'scalar')
        if prop is not None:
            supplier=Chem.ForwardSDMolSupplier(io.BytesIO(prop.text.encode()),removeHs=False);mol=next(supplier)
            if mol is None or mol.GetNumAtoms()!=len(atoms):raise ValueError('Invalid embedded SDF profile')
            for i,a in enumerate(atoms):
                if mol.GetAtomWithIdx(i).GetSymbol()!=a.attrib['elementType'] or mol.GetAtomWithIdx(i).GetFormalCharge()!=int(a.attrib.get('formalCharge','0')):raise ValueError('CML array/SDF identity conflict')
                if all(k in a.attrib for k in ['x3','y3','z3']):
                    p=mol.GetConformer().GetAtomPosition(i)
                    if max(abs(float(a.attrib[k])-v) for k,v in zip(['x3','y3','z3'],[p.x,p.y,p.z]))>.001:raise ValueError('CML array/SDF coordinate conflict')
        else:
            if any(e.tag.split('}')[-1] in ['atomParity','bondStereo'] for e in node.iter()):raise ValueError('Generic CML stereo requires a full external CML backend; no silent stereo loss')
            rw=Chem.RWMol()
            for a in atoms:
                atom=Chem.Atom(a.attrib['elementType']);atom.SetFormalCharge(int(a.attrib.get('formalCharge','0')))
                if 'isotopeNumber' in a.attrib:atom.SetIsotope(int(a.attrib['isotopeNumber']))
                if 'hydrogenCount' in a.attrib:atom.SetNumExplicitHs(int(a.attrib['hydrogenCount']));atom.SetNoImplicit(True)
                rw.AddAtom(atom)
            mol=rw.GetMol()
        orders={'S':1.,'1':1.,'D':2.,'2':2.,'T':3.,'3':3.,'A':1.5,'1.5':1.5};bonds=[]
        if bond_array is not None:
            for b in bond_array:
                a,c=b.attrib['atomRefs2'].split();order=orders[b.attrib['order']];bonds.append((min(ids[a],ids[c]),max(ids[a],ids[c]),order))
        if prop is not None:
            expected={(min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),b.GetBondTypeAsDouble()) for b in mol.GetBonds()}
            # RDKit's CML writer may Kekulize aromatic rings; compare both
            # aromatic and explicit-Kekule bond representations.
            kek=Chem.Mol(mol);Chem.Kekulize(kek,clearAromaticFlags=True);alternate={(min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),b.GetBondTypeAsDouble()) for b in kek.GetBonds()}
            if set(bonds) not in (expected,alternate):raise ValueError('CML array/SDF bond conflict')
        else:
            rw=Chem.RWMol(mol)
            for a,b,o in bonds:rw.AddBond(a,b,{1.:Chem.BondType.SINGLE,2.:Chem.BondType.DOUBLE,3.:Chem.BondType.TRIPLE,1.5:Chem.BondType.AROMATIC}[o])
            mol=rw.GetMol();Chem.SanitizeMol(mol)
            if all(all(k in a.attrib for k in ['x3','y3','z3']) for a in atoms):
                conf=Chem.Conformer(len(atoms));conf.Set3D(True)
                for i,a in enumerate(atoms):conf.SetAtomPosition(i,tuple(float(a.attrib[k]) for k in ['x3','y3','z3']))
                mol.AddConformer(conf);Chem.AssignStereochemistryFrom3D(mol)
        result.append(mol)
    if not result:raise ValueError('No explicit CML molecule records')
    return result
