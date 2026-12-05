"""Domain metadata for reusable parsed coordinate caches.

The caller supplies CCCC's byte cache and TalkCompress's numeric codec.
SSIS owns only atom identity, source/format, units and missingness.
"""
from dataclasses import asdict
from hashlib import sha256
import json
import re

from seqlib.structure_tools import Atom, parse_structure, structure_observations
from seqlib.structured_readers import strict_json

_SCHEMA = 'ssis-parsed-structure/1'
_ATOM_FIELDS = {'id', 'name', 'element', 'residue', 'chain', 'residue_id',
                'model', 'altloc', 'hetero'}


def _digest(data):
    return sha256(data).hexdigest()


def load_structure_record(record, *, cache=None, pack_rows=None, unpack_rows=None,
                          require_cache_hit=False):
    """Return (structure, observations, cache_hit), preserving exact float bits.

    The source receipt is verified even on cache hits. The cache key includes
    parser contract and format, not a mutable PDB identifier. Invalidate by
    incrementing _SCHEMA when the parser/observation contract changes.
    A present but damaged entry fails closed; it is not a silent cache miss.
    require_cache_hit prohibits population or repair during evidence verification.
    """
    if (not isinstance(record, dict) or record.get('schema') != 'structure-download/1'
            or record.get('format') not in ('cif', 'pdb')
            or not isinstance(record.get('text'), str)):
        raise ValueError('expected SSIS structure-download/1')
    source = record['text']
    fmt = record['format']
    identity = _digest(source.encode('utf-8'))
    if record.get('sha256') != identity:
        raise ValueError('source coordinate SHA-256 mismatch')

    def parse():
        return parse_structure(source, format=fmt), structure_observations(source, format=fmt)

    if cache is None:
        if require_cache_hit:
            raise ValueError('required parsed cache is missing')
        structure, observations = parse()
        return structure, observations, False
    if not callable(pack_rows) or not callable(unpack_rows):
        raise ValueError('parsed cache requires the numeric row codec')
    key = _digest((_SCHEMA + '\0' + fmt + '\0' + identity).encode())
    if key in cache:
        meta = strict_json(cache[key].decode('utf-8'))
        if (not isinstance(meta, dict) or set(meta) != {
                'schema', 'unit', 'structure', 'atom_metadata', 'coordinates_sha256', 'observations'}
                or meta['schema'] != _SCHEMA or meta['unit'] != 'angstrom'):
            raise ValueError('parsed cache metadata mismatch')
        structure = meta['structure']
        observations = meta['observations']
        if (not isinstance(structure, dict) or set(structure) != {
                'schema', 'format', 'source_sha256', 'subset'}
                or structure['schema'] != 'structure-atoms/1'
                or structure['format'] != fmt or structure['source_sha256'] != identity
                or not isinstance(observations, dict)
                or observations.get('schema') != 'structure-observations/1'
                or observations.get('format') != fmt
                or observations.get('source_sha256') != identity):
            raise ValueError('parsed cache source identity mismatch')
        coord_key = meta['coordinates_sha256']
        if not isinstance(coord_key, str) or not re.fullmatch(r'[0-9a-f]{64}', coord_key):
            raise ValueError('invalid coordinate digest')
        if coord_key not in cache:
            raise ValueError('parsed cache coordinate packet missing')
        packet = cache[coord_key]
        if _digest(packet) != coord_key:
            raise ValueError('parsed cache coordinate digest mismatch')
        columns, rows = unpack_rows(packet)
        metadata = meta['atom_metadata']
        if (columns != 3 or not isinstance(metadata, list)
                or not 1 <= len(metadata) <= 20000 or len(rows) != len(metadata)):
            raise ValueError('parsed cache row count/shape mismatch')
        atoms = []
        for item, row in zip(metadata, rows):
            if (not isinstance(item, dict) or set(item) != _ATOM_FIELDS
                    or type(item['hetero']) is not bool
                    or any(not isinstance(item[k], str) for k in _ATOM_FIELDS - {'hetero'})
                    or len(row) != 3):
                raise ValueError('parsed cache atom metadata mismatch')
            atoms.append(Atom(**item, x=row[0], y=row[1], z=row[2]))
        return {**structure, 'atoms': atoms}, observations, True

    if require_cache_hit:
        raise ValueError('required parsed cache is missing')
    structure, observations = parse()
    metadata = []
    for atom in structure['atoms']:
        item = asdict(atom)
        for axis in 'xyz':
            del item[axis]
        metadata.append(item)
    packet = pack_rows(((a.x, a.y, a.z) for a in structure['atoms']), columns=3)
    coord_key = _digest(packet)
    meta = dict(schema=_SCHEMA, unit='angstrom',
                structure={k: v for k, v in structure.items() if k != 'atoms'},
                atom_metadata=metadata, coordinates_sha256=coord_key,
                observations=observations)
    encoded = json.dumps(meta, ensure_ascii=False, sort_keys=True,
                         separators=(',', ':'), allow_nan=False).encode('utf-8')
    cache[coord_key] = packet
    cache[key] = encoded  # publish metadata only after coordinates exist
    return structure, observations, False
