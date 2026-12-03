"""Compile explicitly scoped protein force-field tables to the existing vacuum kernel.

No charge/typing guesses, wildcard resolution, parameter fitting or folding.
A caller must select the residue variant and declare the improper terms.
This is a narrow interchange format, not an AMBER/CHARMM importer.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
import math
import re

from seqlib.structure_tools import Atom
from seqlib.vacuum_model import MAX_ATOMS, vacuum_evaluate


_SCOPES = ('ideal-protein-backbone/1', 'ideal-protein-heavy/1')
_MAX_MODEL_ATOMS = 20000


def _digest(value):
    return sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                             separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def _number(value, name, *, lower=None, upper=None, positive=False):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(name + ': finite number required')
    if (lower is not None and value < lower or upper is not None and value > upper
            or positive and value <= 0):
        raise ValueError(name + ': outside supported range')
    return float(value)


def _text(value):
    return isinstance(value, str) and bool(value) and len(value) <= 256


def _key(types):
    types = tuple(types)
    return min(types, types[::-1])


def _typed_rows(rows, atom_types, kind):
    """Normalize symmetric lookup keys; torsion reversal preserves orientation."""
    if not isinstance(rows, list):
        raise ValueError(kind + ': expected explicit table')
    width = {'bonds': 2, 'angles': 3, 'torsions': 4}[kind]
    table = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError(kind + ': invalid row')
        names = row.get('types')
        if (not isinstance(names, list) or len(names) != width
                or any(not _text(t) or t not in atom_types for t in names)):
            raise ValueError(kind + ': unknown or invalid atom types')
        key = _key(names)
        if key in table:
            raise ValueError(kind + ': duplicate type key')
        if kind == 'bonds':
            if set(row) != {'types', 'r0_nm', 'k_kj_mol_nm2'}:
                raise ValueError('invalid bond parameter fields')
            value = dict(r0_nm=_number(row['r0_nm'], 'r0_nm', positive=True),
                         k_kj_mol_nm2=_number(row['k_kj_mol_nm2'], 'bond k', lower=0))
        elif kind == 'angles':
            if set(row) != {'types', 'theta0_deg', 'k_kj_mol_rad2'}:
                raise ValueError('invalid angle parameter fields')
            theta = _number(row['theta0_deg'], 'theta0_deg', positive=True)
            if theta >= 180:
                raise ValueError('theta0_deg must be below 180')
            value = dict(theta0_deg=theta,
                         k_kj_mol_rad2=_number(row['k_kj_mol_rad2'], 'angle k', lower=0))
        else:
            terms = row.get('terms')
            if set(row) != {'types','terms'} or not isinstance(terms,list) or len(terms)>12:
                raise ValueError('torsion requires an explicit list of up to 12 terms')
            value, seen = [], set()
            for term in terms:
                if (not isinstance(term,dict) or set(term)!={'periodicity','phase_deg','k_kj_mol'}
                        or type(term['periodicity']) is not int or not 1<=term['periodicity']<=12):
                    raise ValueError('invalid proper torsion term')
                phase = _number(term['phase_deg'], 'phase', lower=-180, upper=180)
                identity = (term['periodicity'], phase)
                if identity in seen:
                    raise ValueError('duplicate proper torsion term')
                seen.add(identity)
                value.append(dict(periodicity=identity[0], phase_deg=phase,
                                  k_kj_mol=_number(term['k_kj_mol'],'torsion k',lower=0)))
        table[key] = value
    return table


def _model_structure(model):
    if (not isinstance(model,dict) or model.get('schema') not in _SCOPES
            or model.get('unit') != 'angstrom' or model.get('coordinate_status')!='idealized'):
        raise ValueError('expected an SSIS idealized protein model in angstrom')
    nodes, atoms, positions, edges = (model.get(k) for k in
                                    ('nodes','atoms','positions','template_bonds'))
    if (not isinstance(nodes,list) or not 1<=len(nodes)<=_MAX_MODEL_ATOMS
            or any(not _text(i) for i in nodes) or len(set(nodes))!=len(nodes)
            or not isinstance(atoms,list) or len(atoms)!=len(nodes)
            or not isinstance(positions,dict) or set(positions)!=set(nodes)
            or not isinstance(edges,list) or len(edges)>4*len(nodes)):
        raise ValueError('invalid protein model inventory')
    groups, records, names = defaultdict(dict), [], set()
    for identity,atom in zip(nodes,atoms):
        fields=('id','chain','residue_id','residue','name','element')
        if (not isinstance(atom,dict) or any(not _text(atom.get(k)) for k in fields)
                or atom['id']!=identity or atom.get('coordinate_status')!='idealized'
                or atom['element'] not in ('C','N','O','S','H')):
            raise ValueError('invalid or misordered idealized atom')
        group=atom['chain']+':'+atom['residue_id']
        item=(group,atom['name'])
        if item in names or ':' in atom['chain'] or ':' in atom['residue_id']:
            raise ValueError('duplicate atom name or ambiguous residue ID')
        names.add(item)
        groups[group][atom['name']]=(len(records),atom)
        point=positions[identity]
        if not isinstance(point,(tuple,list)) or len(point)!=3:
            raise ValueError('invalid model coordinate row')
        xyz=[_number(v,'coordinate') for v in point]
        records.append(Atom(identity,atom['name'],atom['element'],atom['residue'],
                            atom['chain'],atom['residue_id'],'1','',*xyz))
    index={identity:i for i,identity in enumerate(nodes)}
    bonds, neighbors=set(), [set() for _ in nodes]
    for edge in edges:
        if (not isinstance(edge,(list,tuple)) or len(edge)!=2
                or any(not _text(a) or a not in index for a in edge)):
            raise ValueError('invalid template bond endpoint')
        a,b=sorted(index[i] for i in edge)
        if a==b or (a,b) in bonds:
            raise ValueError('self or duplicate template bond')
        bonds.add((a,b))
        neighbors[a].add(b)
        neighbors[b].add(a)
    if any(len(n)>8 for n in neighbors):
        raise ValueError('template degree exceeds supported bound')
    return {'schema':'structure-atoms/1','format':'idealized-protein',
            'source_sha256':_digest(model),'atoms':records}, groups, sorted(bonds), neighbors, index


def compile_protein_forcefield(model, library, selection):
    """Return coverage and existing vacuum-forcefield/1 only if all required terms match.

    All bond/angle/proper-path keys are exact atom types. An empty proper
    torsion term list explicitly disables that path. Improper parameters are
    declared by ordered model IDs; absence is not inferred. 1-4 scales are
    explicit, and pairs with a shorter 1-2 or 1-3 path remain excluded.
    """
    structure, groups, bonds, neighbors, index = _model_structure(model)
    if (not isinstance(library,dict) or library.get('schema')!='protein-forcefield-library/1'
            or library.get('scope')!=model['schema'] or not _text(library.get('source'))
            or not isinstance(library.get('source_sha256'),str)
            or not re.fullmatch(r'[0-9a-f]{64}',library['source_sha256'])):
        raise ValueError('explicit force-field library with matching model scope and source required')
    if (not isinstance(selection,dict) or selection.get('schema')!='protein-forcefield-selection/1'
            or not isinstance(selection.get('variants'),dict)
            or set(selection['variants'])!=set(groups)
            or not isinstance(selection.get('impropers'),list)):
        raise ValueError('explicit variant for every residue and improper term list required')
    atom_types, variants = library.get('atom_types'), library.get('variants')
    if not isinstance(atom_types,dict) or not isinstance(variants,dict):
        raise ValueError('atom_types and variants tables required')
    types={}
    for name, row in atom_types.items():
        if (not _text(name) or not isinstance(row,dict)
                or set(row)!={'element','sigma_nm','epsilon_kj_mol'}
                or row['element'] not in ('C','N','O','S','H')):
            raise ValueError('invalid atom type')
        types[name]=dict(element=row['element'],
                         sigma_nm=_number(row['sigma_nm'],'sigma',positive=True),
                         epsilon_kj_mol=_number(row['epsilon_kj_mol'],'epsilon',lower=0))
    tables={kind:_typed_rows(library.get(kind),types,kind)
            for kind in ('bonds','angles','torsions')}
    scales=library.get('scale14')
    if not isinstance(scales,dict) or set(scales)!={'coulomb','lj'}:
        raise ValueError('explicit 1-4 Coulomb and LJ scales required')
    scales={k:_number(v,k,lower=0,upper=1) for k,v in scales.items()}
    missing, sites, assigned = [], [None]*len(index), [None]*len(index)
    ids=list(index)
    for group, members in groups.items():
        variant_id=selection['variants'][group]
        if not _text(variant_id):
            raise ValueError('invalid residue variant name')
        variant=variants.get(variant_id)
        if variant is None:
            missing.append(dict(kind='variant',residue_id=group,variant=variant_id))
            continue
        if (not isinstance(variant,dict) or not isinstance(variant.get('atoms'),dict)
                or not _text(variant.get('residue'))):
            raise ValueError('invalid residue variant table')
        if any(a['residue']!=variant['residue'] for _,a in members.values()):
            raise ValueError('residue variant identity mismatch: '+group)
        if set(variant['atoms'])!=set(members):
            missing.append(dict(kind='atom-inventory',residue_id=group,variant=variant_id,
                                missing_names=sorted(set(members)-set(variant['atoms'])),
                                extra_names=sorted(set(variant['atoms'])-set(members))))
        for name,(i,atom) in members.items():
            row=variant['atoms'].get(name)
            if name not in variant['atoms']:
                continue
            if (not isinstance(row,dict) or set(row)!={'type','charge_e'} or not _text(row['type'])):
                raise ValueError('invalid residue site parameters')
            charge=_number(row['charge_e'],'charge_e')
            typ=row['type']
            if typ not in types:
                missing.append(dict(kind='atom-type',atom_id=ids[i],atom_type=typ))
                continue
            if types[typ]['element']!=atom['element']:
                raise ValueError('atom type element mismatch: '+ids[i])
            assigned[i]=typ
            sites[i]=dict(atom_id=ids[i],charge_e=charge,
                          sigma_nm=types[typ]['sigma_nm'],epsilon_kj_mol=types[typ]['epsilon_kj_mol'])
    angles=sorted((a,j,b) for j,ns in enumerate(neighbors)
                  for a,b in combinations(sorted(ns),2))
    proper=set()
    for b,c in bonds:
        for a in neighbors[b]-{c}:
            for d in neighbors[c]-{b,a}:
                proper.add(_key((a,b,c,d)))
    proper=sorted(proper)
    exclusions=set(bonds)|{tuple(sorted((a,b))) for a,_,b in angles}
    pairs14=sorted({tuple(sorted((a,d))) for a,_,_,d in proper}-exclusions)
    params=dict(schema='vacuum-forcefield/1',source_sha256=structure['source_sha256'],
                sites=sites,bonds=[],angles=[],torsions=[],impropers=[],
                pair_scales=[dict(atoms=list(pair),**scales) for pair in pairs14])
    for kind, paths in (('bonds',bonds),('angles',angles),('torsions',proper)):
        for path in paths:
            names=[assigned[i] for i in path]
            row=None if None in names else tables[kind].get(_key(names))
            if row is None:
                missing.append(dict(kind=kind,atom_ids=[ids[i] for i in path],types=names))
                continue
            for term in (row if kind=='torsions' else [row]):
                params[kind].append(dict(atoms=list(path),**term))
    seen=set()
    if len(selection['impropers'])>4*len(ids):
        raise ValueError('improper term count exceeds supported bound')
    for row in selection['impropers']:
        if (not isinstance(row,dict) or set(row)!={'atom_ids','phi0_deg','k_kj_mol_rad2'}
                or not isinstance(row['atom_ids'],list) or len(row['atom_ids'])!=4
                or any(not _text(i) or i not in index for i in row['atom_ids'])):
            raise ValueError('invalid explicitly ordered improper')
        a,b,c,d=(index[i] for i in row['atom_ids'])
        identity=(b,*sorted((a,c,d)))
        if len({a,b,c,d})!=4 or identity in seen or not {a,c,d}<=neighbors[b]:
            raise ValueError('invalid improper connectivity or duplicate')
        seen.add(identity)
        params['impropers'].append(dict(atoms=[a,b,c,d],
            phi0_deg=_number(row['phi0_deg'],'improper phi',lower=-180,upper=180),
            k_kj_mol_rad2=_number(row['k_kj_mol_rad2'],'improper k',lower=0)))
    complete=not missing and all(site is not None for site in sites)
    report=dict(schema='protein-forcefield-assignment/1', scope=model['schema'],
                source_sha256=structure['source_sha256'], library_sha256=_digest(library),
                selection_sha256=_digest(selection), declared_library_source=library['source'],
                declared_library_source_sha256=library['source_sha256'],
                coverage_complete=complete, evaluation_size_supported=len(ids)<=MAX_ATOMS,
                atom_count=len(ids), assigned_atom_count=sum(t is not None for t in assigned),
                expected_bonds=len(bonds), expected_angles=len(angles),
                expected_proper_paths=len(proper), scaled_14_pairs=len(pairs14),
                declared_improper_terms=len(seen), missing=missing,
                total_charge_e=math.fsum(site['charge_e'] for site in sites) if complete else None,
                parameters=params if complete else None,
                limitations='Explicit idealized model scope only; coverage does not validate chemistry, force-field provenance, missing hydrogens, terminal state, rotamers or a physical fold.')
    return report


def evaluate_parameterized_protein(model, library, selection):
    """Use existing energy/force kernel only for complete, bounded assignments."""
    report=compile_protein_forcefield(model,library,selection)
    if not report['coverage_complete']:
        raise ValueError('force-field assignment incomplete; inspect coverage report')
    if not report['evaluation_size_supported']:
        raise ValueError(f"vacuum kernel supports at most {MAX_ATOMS} atoms; inspect coverage report")
    structure,*_= _model_structure(model)
    evaluation=vacuum_evaluate(structure,report['parameters'],model='1')
    evaluation['coordinate_status']='idealized'
    evaluation['atom_ids']=list(model['nodes'])
    return dict(schema='parameterized-protein-vacuum/1',assignment=report,evaluation=evaluation)
