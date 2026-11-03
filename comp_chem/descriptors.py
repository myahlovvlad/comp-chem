"""Public molecular API; every value retains its definition and provider."""
from .api import calculate,compute_molecule,catalog

def ring_count_variant(smiles,kind='total',backend='native'):
    names={'total':'RingCount','aromatic':'NumAromaticRings','aliphatic':'NumAliphaticRings','saturated':'NumSaturatedRings','heterocycles':'NumHeterocycles','aliphatic_carbocycles':'NumAliphaticCarbocycles','aliphatic_heterocycles':'NumAliphaticHeterocycles','aromatic_carbocycles':'NumAromaticCarbocycles','aromatic_heterocycles':'NumAromaticHeterocycles','saturated_carbocycles':'NumSaturatedCarbocycles','saturated_heterocycles':'NumSaturatedHeterocycles'}
    if kind not in names:raise ValueError('Unknown ring variant')
    identifier='rings.'+kind if backend=='native' else names[kind]
    return compute_molecule(smiles,[identifier],backend=backend)['descriptors'][0]

def topological_index(smiles,kind='wiener',backend='native'):
    identifier='topology.'+kind if backend=='native' else {'wiener':'Wiener','randic':'Randic','hosoya':'Hosoya_Z'}.get(kind,kind)
    return compute_molecule(smiles,[identifier],backend=backend)['descriptors'][0]

def vector_family(file,family='WHIM'):
    return compute_molecule(file=file,descriptors=[family],backend='rdkit')['descriptors'][0]
