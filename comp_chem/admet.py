"""Versioned RDKit physicochemical profile; it does not predict ADMET endpoints."""
from pathlib import Path
import hashlib

DESCRIPTORS = (
    'MolWt', 'ExactMolWt', 'MolLogP', 'MolMR', 'TPSA', 'NumHDonors',
    'NumHAcceptors', 'NumRotatableBonds', 'HeavyAtomCount', 'NumHeteroatoms',
    'FractionCSP3', 'RingCount', 'NumAromaticRings', 'NumAliphaticRings',
    'NumSaturatedRings', 'NumAromaticHeterocycles', 'NumAliphaticHeterocycles',
    'NHOHCount', 'NOCount', 'LabuteASA', 'BertzCT', 'BalabanJ',
    'MaxPartialCharge', 'MinPartialCharge', 'qed', 'FormalCharge',
)
SOURCES = [
    'https://www.rdkit.org/docs/GettingStartedInPython.html',
    'https://www.rdkit.org/docs/source/rdkit.Chem.QED.html',
    'https://doi.org/10.1016/S0169-409X(96)00423-1',
    'https://doi.org/10.1021/jm020017n',
]

def profile(smiles=None, *, file=None):
    """Preserve input protonation/tautomer/salts; return rules with exact definitions."""
    from .providers import rdkit_record
    from .contracts import validate_result
    if (smiles is None) == (file is None):
        raise ValueError('Supply exactly one of smiles or file')
    record = {'id': 'molecule', **({'smiles': smiles} if file is None else {'file': str(file)})}
    if file is not None and Path(file).stat().st_size > 16 * 1024 * 1024:
        raise ValueError('Molecule file exceeds 16 MiB')
    result = rdkit_record(record, list(DESCRIPTORS))
    if result['status'] != 'ok':
        raise ValueError(result['error'])
    for entry in result['descriptors']:
        validate_result(entry)
    values = {v['id']: v['value'] for v in result['descriptors'] if v['status'] == 'available'}
    def rule(name, limits, allowed):
        missing = [key for key, _ in limits if key not in values]
        if missing:
            return {'id': name, 'status': 'unavailable', 'passed': None, 'reason': 'Missing: ' + ', '.join(missing)}
        violations = [key for key, limit in limits if values[key] > limit]
        return {'id': name, 'status': 'available', 'passed': len(violations) <= allowed,
                'violations': violations, 'allowed_violations': allowed,
                'definition': {key: {'maximum': limit, 'inclusive': True} for key, limit in limits}}
    result.update(schema='comp-chem.admet-profile.v1', preset='rdkit-drug-design-v1',
                  interpretation='Physicochemical descriptors and heuristics; not measured or predicted absorption, distribution, metabolism, excretion or toxicity.',
                  rules=[rule('lipinski_ro5', [('MolWt', 500), ('MolLogP', 5), ('NumHDonors', 5), ('NumHAcceptors', 10)], 1),
                         rule('veber', [('NumRotatableBonds', 10), ('TPSA', 140)], 0)],
                  unavailable_endpoints=['pKa', 'LogD', 'Caco-2', 'BBB permeability', 'CYP inhibition', 'hERG', 'clearance', 'toxicity'],
                  sources=SOURCES,
                  structure_policy='Input chemical state retained; no salt stripping, neutralization or tautomer selection')
    result['provenance']['input_sha256'] = hashlib.sha256(Path(file).read_bytes() if file is not None else smiles.encode('utf-8')).hexdigest()
    result['provenance']['adapter_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    return result
