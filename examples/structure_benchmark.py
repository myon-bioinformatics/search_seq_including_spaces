"""Explicit, fresh-cache benchmark of the existing observed-structure report.

No new renderer, coordinate codec, network policy or mandatory CI network call.
Run with the same pinned sibling PYTHONPATH as structure_report.py.
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import struct
from time import perf_counter

from structure_report import acquire_pdb, build_report
from seqlib.structure_cache import load_structure_record


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, allow_nan=False,
                       separators=(',', ':')) + '\n').encode('utf-8')


def _cache_bytes(directory):
    return sum(p.stat().st_size for p in directory.glob('*.ccz'))


def _float_bits(atoms):
    return b''.join(struct.pack('>ddd', a.x, a.y, a.z) for a in atoms)


def _marker_positions(figure):
    result = {}
    for trace in figure['data']:
        if trace.get('mode') != 'markers':
            continue
        ids = trace['ids']
        _require(trace['type'] == 'scatter3d' and
                 len(ids) == len(trace['x']) == len(trace['y']) == len(trace['z']),
                 'invalid atom marker trace')
        for i, point in zip(ids, zip(trace['x'], trace['y'], trace['z'])):
            _require(i not in result, 'duplicate marker ID')
            result[i] = point
    return result


def _guide_paths(figure):
    return [t['meta'] for t in figure['data'] if t.get('meta', {}).get('kind')]


def benchmark(identifier, output, *, format='cif', step=.01, max_error=.01):
    """Measure one cold/warm pair; require a new output/cache directory."""
    from cacherecycle import BinaryCache
    from talkcompress import pack_numeric_rows, unpack_numeric_rows, unpack_integer_rows
    from pythlib.coordinate_frames import restore_coordinate_frame

    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    source_dir = output / 'source'
    parsed_dir = output / 'parsed'
    preview_dir = output / 'preview'
    source_cache = BinaryCache(source_dir, max_bytes=8*1024*1024)
    parsed_cache = BinaryCache(parsed_dir, max_bytes=16*1024*1024)
    preview_cache = BinaryCache(preview_dir)
    seconds, sizes = {}, {}

    def timed(name, operation):
        start = perf_counter()
        value = operation()
        seconds[name] = perf_counter() - start
        return value

    record = timed('acquire_cold_with_ccz_write',
                   lambda: acquire_pdb(identifier, source_cache, format=format))
    repeated = timed('acquire_offline_ccz_read',
                     lambda: acquire_pdb(identifier, source_cache, format=format, offline=True))
    raw = record['text'].encode('utf-8')
    key = sha256(record['source'].encode()).hexdigest()
    _require(record == repeated and source_cache[key] == raw
             and sha256(raw).hexdigest() == record['sha256'], 'source roundtrip mismatch')
    sizes.update(source_utf8=len(raw), source_ccz=_cache_bytes(source_dir))

    def pack_rows(rows, *, columns):
        packet = timed('tnr1_pack', lambda: pack_numeric_rows(rows, columns=columns))
        sizes['tnr1_packet'] = len(packet)
        return packet

    def unpack_rows(packet):
        return timed('tnr1_unpack', lambda: unpack_numeric_rows(packet))

    codecs = dict(pack_rows=pack_rows, unpack_rows=unpack_rows)
    original, observations, miss = timed('parsed_cache_cold', lambda: load_structure_record(
        record, cache=parsed_cache, **codecs))
    restored, repeated_observations, hit = timed('parsed_cache_warm',
        lambda: load_structure_record(repeated, cache=parsed_cache, **codecs))
    bits = _float_bits(original['atoms'])
    _require(not miss and hit and original == restored and observations == repeated_observations
             and bits == _float_bits(restored['atoms']), 'parsed cache roundtrip mismatch')
    sizes.update(parsed_xyz_binary64=len(bits), parsed_ccz_total=_cache_bytes(parsed_dir))

    exact = timed('report_exact_warm', lambda: build_report(record, parsed_cache=parsed_cache))
    report = timed('report_with_preview_warm', lambda: build_report(
        repeated, parsed_cache=parsed_cache, preview_options=dict(step=step, max_error=max_error)))
    _require(exact[:4] == report[:4], 'preview changed authoritative graph, guides or figure')
    graph, paths, figure, _, page, preview = report
    manifest, packet, approx_figure = preview
    ids = manifest['point_ids']
    authoritative = {a['id']: tuple(a[k] for k in 'xyz')
                     for a in graph['nodes'] if a['type'] == 'Atom'}
    _require(ids == list(authoritative) and _marker_positions(figure) == authoritative,
             'original marker coordinates or IDs changed')
    digest = manifest['packet_sha256']
    timed('preview_ccz_write', lambda: preview_cache.__setitem__(digest, packet))
    saved = timed('preview_ccz_read', lambda: preview_cache[digest])
    _require(saved == packet and sha256(saved).hexdigest() == digest, 'preview packet changed')
    width, rows = timed('tni1_unpack', lambda: unpack_integer_rows(saved))
    _require(width == manifest['rank'] and len(rows) == len(ids), 'preview packet shape changed')
    points = timed('preview_frame_restore', lambda: restore_coordinate_frame(
        manifest['origin'], manifest['basis'], rows, step=manifest['step']))
    approximate = dict(zip(ids, map(tuple, points)))
    _require(len(points) == len(ids) and _marker_positions(approx_figure) == approximate
             and _guide_paths(figure) == _guide_paths(approx_figure)
             and all(t.get('ids') or t.get('meta', {}).get('kind') for t in approx_figure['data']),
             'approximate figure changed identities, guides or included contacts')
    distances = [math.dist(authoritative[i], approximate[i]) for i in ids]
    maximum = max(distances)
    rms = math.sqrt(math.fsum(d*d for d in distances)/len(distances))
    _require(maximum <= max_error and
             math.isclose(maximum, manifest['error']['max_distance'], rel_tol=1e-12, abs_tol=1e-12)
             and math.isclose(rms, manifest['error']['rms_distance'], rel_tol=1e-12, abs_tol=1e-12),
             'restored preview error disagrees with manifest or threshold')
    _require('Plotly.newPlot' in page and 'coordinate-preview' in page, 'missing Plotly panels')

    artifacts = {'graph.json': _json_bytes(graph), 'backbone.json': _json_bytes(paths),
                 'figure.json': _json_bytes(figure), 'preview-figure.json': _json_bytes(approx_figure),
                 'preview.json': _json_bytes(manifest), 'preview.tni': packet,
                 'structure.html': page.encode('utf-8')}
    for name, content in artifacts.items():
        (output/name).write_bytes(content)
    sizes.update(preview_xyz_binary64=24*len(ids), tni1_packet=len(packet),
                 preview_ccz=_cache_bytes(preview_dir),
                 preview_manifest=len(artifacts['preview.json']),
                 preview_packet_and_manifest=len(packet)+len(artifacts['preview.json']),
                 preview_ccz_and_manifest=_cache_bytes(preview_dir)+len(artifacts['preview.json']))
    result = dict(schema='ssis-structure-benchmark/1', id=record['id'], format=format,
                  source=record['source'], source_sha256=record['sha256'], model=graph['model'],
                  parsed_atoms=len(original['atoms']), preview_atoms=len(ids),
                  basis='identity', step_angstrom=step, max_allowed_error_angstrom=max_error,
                  exact_max_error_angstrom=0., exact_rms_error_angstrom=0.,
                  preview_max_error_angstrom=maximum, preview_rms_error_angstrom=rms,
                  sizes_bytes=sizes, seconds=seconds,
                  artifacts_bytes={name: len(content) for name,content in artifacts.items()},
                  python=platform.python_version(), platform=platform.platform(), samples=1,
                  browser_render_seconds=None, browser_render_status='not measured')
    (output/'benchmark.json').write_bytes(_json_bytes(result))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdb', required=True)
    parser.add_argument('--format', choices=('cif', 'pdb'), default='cif')
    parser.add_argument('--out', type=Path, required=True, help='new directory, including fresh caches')
    parser.add_argument('--preview-step', type=float, default=.01)
    parser.add_argument('--preview-max-error', type=float, default=.01)
    args = parser.parse_args()
    result = benchmark(args.pdb, args.out, format=args.format,
                       step=args.preview_step, max_error=args.preview_max_error)
    print(json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == '__main__':
    main()
