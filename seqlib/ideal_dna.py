"""Sequence-derived ideal B-like DNA guide, not an all-atom structure."""
import math

_COMPLEMENT = str.maketrans('ACGT', 'TGCA')
MAX_BASE_PAIRS = 10000


def ideal_dna_helix(sequence, *, radius_angstrom=10., rise_angstrom=3.4,
                    bases_per_turn=10.5):
    """Produce paired 5'-to-3' strands and explicit idealized guide positions.

    Each point represents a residue, not an atom. Diametrically opposed
    strands intentionally omit grooves and local sequence-dependent geometry.
    No contacts, chemical bonds, force field or experimental data inferred.
    """
    if (not isinstance(sequence, str) or not 1 <= len(sequence) <= MAX_BASE_PAIRS
            or any(base not in 'ACGT' for base in sequence)):
        raise ValueError('DNA sequence must be 1..10000 uppercase A/C/G/T bases')
    for value in (radius_angstrom, rise_angstrom, bases_per_turn):
        if type(value) not in (int, float) or not 0.1 <= value <= 100.:
            raise ValueError('helix parameters must be finite in [0.1, 100]')
    if bases_per_turn <= 2.:
        raise ValueError('bases_per_turn must be greater than 2')
    n = len(sequence)
    complement = sequence.translate(_COMPLEMENT)[::-1]
    nodes = [f'{strand}:{i+1}' for strand in ('A','B') for i in range(n)]
    positions = {}
    pairs = []
    for i in range(n):
        a, b = f'A:{i+1}', f'B:{n-i}'
        theta = math.tau * i / bases_per_turn
        x, y, z = radius_angstrom*math.cos(theta), radius_angstrom*math.sin(theta), i*rise_angstrom
        positions[a] = [x, y, z]
        positions[b] = [-x, -y, z]
        pairs.append([a,b])
    labels = {f'{strand}:{i+1}': base for strand, seq in
              (('A', sequence), ('B', complement)) for i, base in enumerate(seq)}
    backbones = [[f'{strand}:{i}', f'{strand}:{i+1}']
                 for strand in ('A','B') for i in range(1,n)]
    return {'schema':'ideal-dna-guide/1', 'unit':'angstrom',
            'coordinate_status':'idealized', 'sequences_5to3':{'A':sequence,'B':complement},
            'parameters':{'radius_angstrom':radius_angstrom, 'rise_angstrom':rise_angstrom,
                          'bases_per_turn':bases_per_turn},
            'nodes':nodes, 'positions':positions, 'labels':labels,
            'backbone_guides':backbones, 'base_pair_guides':pairs,
            'limitations':'Residue guide only; not atom positions, experimental structure, chemical bonds or a parameterized forcefield.'}
