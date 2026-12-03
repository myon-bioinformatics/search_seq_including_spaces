"""Canonical peptide heavy-atom templates using explicit CCD ideal coordinates.

CCD is a residue reference, not a deposited structure or a force field.
SSIS owns the residue topology, PythDRagoras owns the rigid geometry.
"""
from hashlib import sha256
import math
import json
from pathlib import Path
import re
from types import MappingProxyType

from seqlib.ideal_protein import ideal_protein_backbone
from seqlib.protein.residues import CANONICAL, RESIDUES
from seqlib.structure_tools import _cif_rows
from seqlib.structured_readers import strict_json

# Standard residue heavy-atom connectivity excluding terminal OXT.
# The CCD must match this topology; no bond order or coordinates are guessed.
_SIDE = {
    'A':'CA-CB',
    'R':'CA-CB CB-CG CG-CD CD-NE NE-CZ CZ-NH1 CZ-NH2',
    'N':'CA-CB CB-CG CG-OD1 CG-ND2',
    'D':'CA-CB CB-CG CG-OD1 CG-OD2',
    'C':'CA-CB CB-SG',
    'E':'CA-CB CB-CG CG-CD CD-OE1 CD-OE2',
    'Q':'CA-CB CB-CG CG-CD CD-OE1 CD-NE2',
    'G':'',
    'H':'CA-CB CB-CG CG-ND1 ND1-CE1 CE1-NE2 NE2-CD2 CD2-CG',
    'I':'CA-CB CB-CG1 CB-CG2 CG1-CD1',
    'L':'CA-CB CB-CG CG-CD1 CG-CD2',
    'K':'CA-CB CB-CG CG-CD CD-CE CE-NZ',
    'M':'CA-CB CB-CG CG-SD SD-CE',
    'F':'CA-CB CB-CG CG-CD1 CG-CD2 CD1-CE1 CD2-CE2 CE1-CZ CE2-CZ',
    'P':'CA-CB CB-CG CG-CD CD-N',
    'S':'CA-CB CB-OG',
    'T':'CA-CB CB-OG1 CB-CG2',
    'W':'CA-CB CB-CG CG-CD1 CD1-NE1 NE1-CE2 CE2-CD2 CD2-CG CD2-CE3 CE3-CZ3 CZ3-CH2 CH2-CZ2 CZ2-CE2',
    'Y':'CA-CB CB-CG CG-CD1 CG-CD2 CD1-CE1 CD2-CE2 CE1-CZ CE2-CZ CZ-OH',
    'V':'CA-CB CB-CG1 CB-CG2',
}
_BACKBONE = ('N','CA','C','O')
_RESIDUE_CODES = {RESIDUES[c].name3.upper():c for c in CANONICAL}
_CCD_URL = 'https://files.rcsb.org/ligands/download/'
MAX_CCD_BYTES = 256*1024


def _edge(a,b):
    return tuple(sorted((a,b)))


def residue_topology(code):
    """Return expected heavy-atom names and unordered canonical bond pairs."""
    if not isinstance(code,str) or code not in CANONICAL:
        raise ValueError('canonical residue code required')
    edges = {_edge(*token.split('-')) for token in
             ('N-CA CA-C C-O '+_SIDE[code]).split()}
    names = {name for edge in edges for name in edge}
    return names,edges


def _template_digest(template):
    payload={k:v for k,v in template.items() if k!='template_sha256'}
    return sha256(json.dumps(payload,sort_keys=True,ensure_ascii=False,
                             separators=(',',':'),allow_nan=False).encode('utf-8')).hexdigest()


def _validate_template(template,code):
    if not isinstance(template,dict) or template.get('schema')!='ccd-residue-template/1':
        raise ValueError('invalid CCD residue template')
    if (template.get('code')!=code or template.get('residue')!=RESIDUES[code].name3.upper()
            or not isinstance(template.get('source_sha256'),str)
            or not re.fullmatch(r'[0-9a-f]{64}',template['source_sha256'])
            or not isinstance(template.get('source'),str) or not template['source']):
        raise ValueError('CCD template identity mismatch')
    names,expected = residue_topology(code)
    atoms = template.get('atoms')
    if not isinstance(atoms,dict) or set(atoms)!=names:
        raise ValueError('CCD heavy-atom names do not match canonical residue')
    for name,atom in atoms.items():
        if (not isinstance(atom,dict) or set(atom)!={'element','position','stereo'}
                or atom['element']!=name[0] or atom['stereo'] not in ('R','S','N','?','.')
                or not isinstance(atom['position'],(list,tuple)) or len(atom['position'])!=3
                or any(type(v) not in (int,float) or not -1000<=v<=1000 for v in atom['position'])):
            raise ValueError('invalid CCD ideal atom coordinate or element')
    bonds = template.get('bonds')
    if not isinstance(bonds,list):
        raise ValueError('CCD bonds must be a list')
    found=set()
    for bond in bonds:
        if (not isinstance(bond,dict) or set(bond)!={'atoms','order','aromatic'}
                or not isinstance(bond['atoms'],list) or len(bond['atoms'])!=2
                or any(not isinstance(a,str) or a not in atoms for a in bond['atoms'])
                or bond['order'] not in ('SING','DOUB','TRIP','AROM','DELO')
                or type(bond['aromatic']) is not bool):
            raise ValueError('invalid CCD bond')
        a,b=bond['atoms']
        pair=_edge(a,b)
        if pair in found or pair not in expected:
            raise ValueError('duplicate or unexpected CCD bond')
        found.add(pair)
        distance=math.dist(atoms[a]['position'],atoms[b]['position'])
        if not .5<=distance<=3.:
            raise ValueError('CCD bond distance outside broad structural guard')
    if found!=expected:
        raise ValueError('incomplete canonical CCD connectivity')
    if template.get('template_sha256')!=_template_digest(template):
        raise ValueError('CCD parsed template digest mismatch')
    return template


def parse_ccd_template(text,code,*,source='explicit CCD text'):
    """Read the existing CIF tokenizer's atom/bond loops, using only ideal XYZ."""
    if (not isinstance(code,str) or code not in CANONICAL or not isinstance(text,str)
            or len(text.encode('utf-8'))>MAX_CCD_BYTES):
        raise ValueError('bounded canonical CCD component required')
    residue=RESIDUES[code].name3.upper()
    atoms,all_names,bond_rows={},set(),[]
    for row in _cif_rows(text,('_chem_comp_atom.','_chem_comp_bond.')):
        prefix=next(iter(row)).split('.',1)[0]+'.'
        def value(name):
            if prefix+name not in row:
                raise ValueError('required CCD field missing: '+name)
            return row[prefix+name]
        if value('comp_id')!=residue:
            raise ValueError('CCD component ID mismatch')
        if prefix=='_chem_comp_atom.':
            name,element=value('atom_id'),value('type_symbol').upper()
            if not name or name in all_names:
                raise ValueError('duplicate CCD atom ID')
            all_names.add(name)
            if element in ('H','D') or name=='OXT':
                continue
            positions=[float(value('pdbx_model_Cartn_'+axis+'_ideal')) for axis in 'xyz']
            atoms[name]={'element':element,'position':positions,
                         'stereo':value('pdbx_stereo_config')}
        else:
            a,b=value('atom_id_1'),value('atom_id_2')
            order,aromatic=value('value_order'),value('pdbx_aromatic_flag')
            if aromatic not in ('Y','N'):
                raise ValueError('invalid CCD aromatic flag')
            bond_rows.append({'atoms':[a,b],'order':order,'aromatic':aromatic=='Y'})
    bonds=[]
    for bond in bond_rows:
        a,b=bond['atoms']
        if a not in all_names or b not in all_names:
            raise ValueError('CCD bond references unknown atom')
        if a in atoms and b in atoms:
            bonds.append(bond)
    template={'schema':'ccd-residue-template/1','code':code,'residue':residue,
              'source':source,'source_sha256':sha256(text.encode('utf-8')).hexdigest(),
              'atoms':atoms,'bonds':bonds}
    template['template_sha256']=_template_digest(template)
    return _validate_template(template,code)


def build_template_bank(load):
    """Load all twenty canonical CCD components using an explicit source callback.

    load(residue) -> (text,source). No implicit network or invented templates.
    """
    if not callable(load):
        raise ValueError('explicit CCD loader required')
    templates={}
    for code in sorted(CANONICAL):
        text,source=load(RESIDUES[code].name3.upper())
        templates[code]=parse_ccd_template(text,code,source=source)
    return {'schema':'protein-ccd-bank/1','unit':'angstrom','templates':templates,
            'scope':'standard heavy atoms excluding terminal OXT; isolated CCD ideal conformations'}


def local_template_bank(directory):
    root=Path(directory)
    def load(residue):
        path=root/(residue+'.cif')
        with path.open('rb') as handle:
            raw=handle.read(MAX_CCD_BYTES+1)
        if len(raw)>MAX_CCD_BYTES:
            raise ValueError('CCD file exceeds byte limit')
        return raw.decode('utf-8'),str(path)
    return build_template_bank(load)


def acquire_template_bank(*,cache,offline=False,transport=None):
    """Explicit one-time CCD acquisition through existing SSIS Client/CCCC."""
    from seqlib.acquisition import Client
    if cache is None:
        raise ValueError('CCD acquisition requires an explicit byte cache')
    def unavailable(*args,**kwargs):
        raise ValueError('offline CCD cache miss')
    options={'transport':unavailable} if offline else ({'transport':transport} if transport else {})
    client=Client(cache=cache,max_bytes=MAX_CCD_BYTES,**options)
    def load(residue):
        url=_CCD_URL+residue+'.cif'
        return client.fetch(url),url
    return build_template_bank(load)


def read_template_bank(path):
    with Path(path).open('rb') as handle:
        raw=handle.read(2*1024*1024+1)
    if len(raw)>2*1024*1024:
        raise ValueError('CCD bank exceeds byte limit')
    return strict_json(raw.decode('utf-8'))


def ideal_protein_heavy(sequence,bank,*,phi_deg=-120.,psi_deg=140.,omega_deg=180.,
                        max_anchor_error_angstrom=.35):
    """Place validated isolated CCD side chains on a uniform initial backbone.

    Keep all original backbone positions/IDs. Preserve template chirality by
    rigid transfer; proline closure residuals are measured, never repaired
    by stretching. This is not a folded or parameterized molecular model.
    """
    if (type(max_anchor_error_angstrom) not in (int,float)
            or not 0<=max_anchor_error_angstrom<=10):
        raise ValueError('invalid max anchor error')
    if (not isinstance(bank,dict) or bank.get('schema')!='protein-ccd-bank/1'
            or bank.get('unit')!='angstrom' or not isinstance(bank.get('templates'),dict)
            or set(bank['templates'])!=set(CANONICAL)):
        raise ValueError('complete twenty-residue CCD bank required')
    if not isinstance(sequence,str) or not sequence or any(c not in CANONICAL for c in sequence):
        raise ValueError('canonical protein sequence required')
    templates={c:_validate_template(bank['templates'][c],c) for c in CANONICAL}
    try:
        from pythlib.coordinate_frames import transfer_local_points
    except ImportError as error:
        raise ValueError('side-chain placement requires the pinned PythDRagoras provider') from error
    model=ideal_protein_backbone(sequence,phi_deg=phi_deg,psi_deg=psi_deg,omega_deg=omega_deg)
    details={}
    diagnostics=[]
    for i,code in enumerate(sequence,1):
        prefix=f'A:{i}:'
        template=templates[code]
        atoms=template['atoms']
        names=list(_BACKBONE)+sorted(set(atoms)-set(_BACKBONE))
        anchors=('C','N','CA')
        mapped=transfer_local_points([atoms[name]['position'] for name in names],
                                    source_anchors=[atoms[name]['position'] for name in anchors],
                                    target_anchors=[model['positions'][prefix+name] for name in anchors])
        candidate=dict(zip(names,mapped))
        anchor_error=max(math.dist(candidate[name],model['positions'][prefix+name]) for name in anchors)
        if anchor_error>max_anchor_error_angstrom:
            raise ValueError(f'{prefix} CCD anchor mismatch: {anchor_error:.6g} Å')
        for name in names[len(_BACKBONE):]:
            identity=prefix+name
            model['nodes'].append(identity)
            model['positions'][identity]=candidate[name]
            model['labels'][identity]=f'{template["residue"]}{i} {name}'
            model['atoms'].append({'id':identity,'chain':'A','residue':template['residue'],
                                    'residue_id':str(i),'name':name,'element':atoms[name]['element'],
                                    'coordinate_status':'idealized',
                                    'template_sha256':template['template_sha256'],
                                    'source_sha256':template['source_sha256'],
                                    'template_stereo':atoms[name]['stereo']})
        deviations=[]
        for bond in template['bonds']:
            a,b=bond['atoms']
            edge=[prefix+a,prefix+b]
            key=_edge(*edge)
            details[key]={'order':bond['order'],'aromatic':bond['aromatic'],'source':'CCD'}
            if a not in _BACKBONE or b not in _BACKBONE:
                model['template_bonds'].append(edge)
            expected=math.dist(atoms[a]['position'],atoms[b]['position'])
            actual=math.dist(model['positions'][edge[0]],model['positions'][edge[1]])
            deviations.append(abs(actual-expected))
        if i>1:
            details[_edge(f'A:{i-1}:C',prefix+'N')]={'order':'SING','aromatic':False,'source':'peptide-template'}
        diagnostics.append({'residue_id':str(i),'code':code,
                            'anchor_max_error_angstrom':anchor_error,
                            'bond_max_deviation_angstrom':max(deviations)})
    model.update(schema='ideal-protein-heavy/1',
                 template_bond_details=[{'atoms':edge,**details[_edge(*edge)]}
                                        for edge in model['template_bonds']],
                 ccd_sources={c:{k:templates[c][k] for k in ('residue','source','source_sha256','template_sha256')}
                              for c in sorted(set(sequence))},
                 placement_diagnostics=diagnostics,
                 max_anchor_error_angstrom=max_anchor_error_angstrom,
                 limitations='Idealized heavy atoms only, excluding H and terminal OXT. Isolated CCD conformers; no rotamer search, clash relaxation, partial charges, force field, or fold prediction.')
    return model
