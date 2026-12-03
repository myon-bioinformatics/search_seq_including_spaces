"""Explicit idealized peptide backbone templates, never a predicted protein fold.

The rounded uniform template follows the scale of conventional peptide
geometry (Tien et al., PeerJ 2013, doi:10.7717/peerj.80). It is deliberately
not residue-specific force-field data. PythDRagoras owns point placement.
"""
from collections import defaultdict
from hashlib import sha256
import math
import re
from types import MappingProxyType

from seqlib.protein.residues import CANONICAL, RESIDUES

BACKBONE_TEMPLATE = MappingProxyType({
    'N_CA': 1.46, 'CA_C': 1.52, 'C_N': 1.33, 'C_O': 1.23,
    'N_CA_C_deg': 110.9, 'CA_C_N_deg': 116.6,
    'C_N_CA_deg': 121.4, 'CA_C_O_deg': 120.5,
})
MAX_RESIDUES = 5000


def _sequence(sequence):
    if (not isinstance(sequence, str) or not 1 <= len(sequence) <= MAX_RESIDUES
            or any(code not in CANONICAL for code in sequence)):
        raise ValueError('protein sequence must contain 1..5000 canonical uppercase residues')
    return sequence


def _angles(values, size, name):
    if type(values) in (int, float):
        values = [values] * size
    if (not isinstance(values, (list, tuple)) or len(values) != size
            or any(type(v) not in (int, float) or not -180 <= v <= 180 for v in values)):
        raise ValueError(f'{name} requires finite degrees in [-180,180], one per residue')
    return list(values)


def _placement():
    try:
        from pythlib.coordinate_frames import place_internal_point
    except ImportError as error:
        raise ValueError('protein backbone requires the pinned PythDRagoras coordinate_frames provider') from error
    return place_internal_point


def read_protein_fasta(path):
    """Use the existing sequence reader; reject ambiguous multi-record input."""
    from contextlib import closing
    from seqlib.sequence_readers import read_sequences
    with closing(iter(read_sequences(path, format='fasta'))) as records:
        first = next(records, None)
        if first is None or next(records, None) is not None:
            raise ValueError('protein FASTA must contain exactly one record')
        return _sequence(first.sequence)


def ideal_protein_backbone(sequence, *, phi_deg=-120., psi_deg=140., omega_deg=180.):
    """Assemble N, CA, C, O from internal coordinates and a shared local frame.

    Angles can be scalars or explicit arrays of length len(sequence). phi[0]
    and omega[0] have no previous peptide; psi[-1] places an ideal terminal
    carbonyl orientation. Side chains, H, OXT and protonation are not built.
    """
    sequence = _sequence(sequence)
    n = len(sequence)
    phi = _angles(phi_deg,n,'phi')
    psi = _angles(psi_deg,n,'psi')
    omega = _angles(omega_deg,n,'omega')
    place = _placement()
    t = BACKBONE_TEMPLATE
    angle = math.radians(t['N_CA_C_deg'])
    nitrogen = [0.,0.,0.]
    alpha = [t['N_CA'],0.,0.]
    carbon = [alpha[0]-t['CA_C']*math.cos(angle),t['CA_C']*math.sin(angle),0.]
    nodes, labels, positions, bonds, guides, atoms = [], {}, {}, [], [], []
    for i, code in enumerate(sequence):
        if i:
            next_n = place(nitrogen,alpha,carbon,distance=t['C_N'],
                           angle_deg=t['CA_C_N_deg'],torsion_deg=psi[i-1])
            next_ca = place(alpha,carbon,next_n,distance=t['N_CA'],
                            angle_deg=t['C_N_CA_deg'],torsion_deg=omega[i])
            next_c = place(carbon,next_n,next_ca,distance=t['CA_C'],
                           angle_deg=t['N_CA_C_deg'],torsion_deg=phi[i])
            nitrogen,alpha,carbon = next_n,next_ca,next_c
        oxygen = place(nitrogen,alpha,carbon,distance=t['C_O'],
                       angle_deg=t['CA_C_O_deg'],torsion_deg=(psi[i]+180.)%360.)
        prefix = f'A:{i+1}:'
        res = RESIDUES[code].name3.upper()
        for name, point, element in zip(('N','CA','C','O'),(nitrogen,alpha,carbon,oxygen),
                                        ('N','C','C','O')):
            identity = prefix+name
            nodes.append(identity)
            labels[identity] = f'{res}{i+1} {name}'
            positions[identity] = point
            atoms.append({'id':identity,'chain':'A','residue':res,'residue_id':str(i+1),
                          'name':name,'element':element,'coordinate_status':'idealized'})
        bonds.extend([[prefix+'N',prefix+'CA'],[prefix+'CA',prefix+'C'],[prefix+'C',prefix+'O']])
        if i:
            bonds.append([f'A:{i}:C',prefix+'N'])
            guides.append([f'A:{i}:CA',prefix+'CA'])
    return {'schema':'ideal-protein-backbone/1','unit':'angstrom',
            'coordinate_status':'idealized','sequence':sequence,
            'sequence_sha256':sha256(sequence.encode('ascii')).hexdigest(),
            'template':dict(t),'torsions_deg':{'phi':phi,'psi':psi,'omega':omega},
            'nodes':nodes,'positions':positions,'labels':labels,'atoms':atoms,
            'template_bonds':bonds,
            'template_bond_details':[{'atoms':edge,
                'order':'DOUB' if edge[0].endswith(':C') and edge[1].endswith(':O') else 'SING',
                'aromatic':False,'source':'peptide-template'} for edge in bonds],
            'backbone_guides':guides,
            'limitations':'Uniform N/CA/C/O template only; no side chains, hydrogen, OXT, validated force field, steric relaxation or folded structure.'}


def propose_missing_backbone_oxygen(graph, observations, requests):
    """Propose only explicitly requested, absent O atoms from observed anchors.

    Do not mutate the graph. Require an unambiguous standard residue, its
    N/CA/C, next sequential residue's N, positive occupancy and no altlocs.
    Terminal/gap/insertion-code/ambiguous cases remain unresolved.
    """
    if (graph.get('schema')!='structure-graph/1' or graph.get('unit')!='angstrom'
            or observations.get('schema')!='structure-observations/1'
            or not graph.get('source_sha256')
            or observations.get('source_sha256')!=graph['source_sha256']):
        raise ValueError('matching structure and observation evidence required')
    if not isinstance(requests,(list,tuple)) or len(requests)>MAX_RESIDUES:
        raise ValueError('bounded explicit missing-residue requests required')
    def identity(a):
        return tuple(a[k] for k in ('model','source_atom_id','chain','residue_id','name','altloc'))
    excluded = {identity(a) for k in ('zero_occupancy_atoms','unknown_occupancy_atoms')
                for a in observations[k]}
    groups = defaultdict(list)
    for atom in graph['nodes']:
        if atom['type']=='Atom' and atom['model']==graph['model'] and not atom.get('hetero'):
            groups[(atom['chain'],atom['residue_id'])].append(atom)
    allowed = {RESIDUES[code].name3.upper() for code in CANONICAL}
    seen, results = set(), []
    for request in requests:
        if (not isinstance(request,dict) or set(request)!={'chain','residue_id','residue'}
                or any(not isinstance(v,str) for v in request.values())):
            raise ValueError('each request needs chain, residue_id and residue')
        chain,number,residue = (request[k] for k in ('chain','residue_id','residue'))
        key=(chain,number)
        if key in seen:
            raise ValueError('duplicate missing-residue request')
        seen.add(key)
        row={**request,'atom_name':'O','status':'unresolved'}
        results.append(row)
        # Do not guess insertion codes or join across numbering gaps.
        if not re.fullmatch(r'-?[0-9]+',number) or residue not in allowed:
            row['reason']='unsupported-residue-number-or-kind'
            continue
        following=str(int(number)+1)
        current=groups[key]
        next_atoms=groups[(chain,following)]
        if not current or {a['residue'] for a in current}!={residue}:
            row['reason']='missing-or-ambiguous-residue'
            continue
        if any(a['name']=='O' for a in current):
            row['reason']='oxygen-already-deposited'
            continue
        def single(atoms,name):
            candidates=[a for a in atoms if a['name']==name]
            if len(candidates)!=1:
                return None
            a=candidates[0]
            if a['altloc'] or identity(a) in excluded:
                return None
            return a
        anchors=[single(current,k) for k in ('N','CA','C')]
        if len({a['residue'] for a in next_atoms})!=1 or next_atoms[0]['residue'] not in allowed:
            row['reason']='missing-or-ambiguous-next-residue'
            continue
        anchors.append(single(next_atoms,'N'))
        if any(a is None for a in anchors):
            row['reason']='unresolved-anchor'
            continue
        n,ca,c,next_n=([a[k] for k in 'xyz'] for a in anchors)
        if not (1.1<=math.dist(n,ca)<=1.9 and 1.2<=math.dist(ca,c)<=1.9
                and 1.0<=math.dist(c,next_n)<=1.7):
            row['reason']='anchor-distance-outside-template-range'
            continue
        place=_placement()
        try:
            oxygen=place(next_n,ca,c,distance=BACKBONE_TEMPLATE['C_O'],
                                angle_deg=BACKBONE_TEMPLATE['CA_C_O_deg'],torsion_deg=180.)
        except ValueError:
            row['reason']='invalid-local-frame'
            continue
        row.update(status='candidate',coordinate_status='modeled-candidate',
                   position_angstrom=oxygen,anchor_ids=[a['id'] for a in anchors],
                   method='ideal-carbonyl-opposite-next-N')
    return {'schema':'backbone-oxygen-candidates/1','unit':'angstrom',
            'source_sha256':graph['source_sha256'],'model':graph['model'],
            'candidates':results,'limitations':'Separate hypotheses; no observed coordinates overwritten or force-field completeness claimed.'}
