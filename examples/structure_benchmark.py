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

from structure_report import acquire_pdb, build_report, observed_structure_graph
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


def _validate_preview(graph, manifest, figure, approx_figure, points, max_error):
    """Match molecular identities and guides; delegate the numerical metric."""
    from pythlib.coordinate_frames import coordinate_error

    ids = manifest['point_ids']
    atoms = [a for a in graph['nodes'] if a['type'] == 'Atom']
    authoritative = {a['id']: tuple(a[k] for k in 'xyz') for a in atoms}
    _require(len(atoms) == len(authoritative) and ids == list(authoritative)
             and _marker_positions(figure) == authoritative,
             'original marker coordinates or IDs changed')
    approximate = dict(zip(ids, map(tuple, points)))
    _require(len(points) == len(ids) and _marker_positions(approx_figure) == approximate
             and _guide_paths(figure) == _guide_paths(approx_figure)
             and all(t.get('ids') or t.get('meta', {}).get('kind') for t in approx_figure['data']),
             'approximate figure changed identities, guides or included contacts')
    errors = coordinate_error([authoritative[i] for i in ids], points, max_error=max_error)
    reported = manifest['error']
    _require(all(math.isclose(errors[k], reported[k], rel_tol=1e-12, abs_tol=1e-12)
                 for k in ('max_distance', 'rms_distance'))
             and len(reported['point_distances']) == len(ids)
             and all(math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-12)
                     for x, y in zip(errors['point_distances'], reported['point_distances'])),
             'restored preview error disagrees with manifest or threshold')
    return errors


def _storage_sizes(output, *, source_bytes, parsed_atoms, tnr1_bytes,
                   preview_atoms, tni1_bytes, manifest_bytes):
    preview_ccz = _cache_bytes(output/'preview')
    return dict(source_utf8=source_bytes, source_ccz=_cache_bytes(output/'source'),
                tnr1_packet=tnr1_bytes, parsed_xyz_binary64=24*parsed_atoms,
                parsed_ccz_total=_cache_bytes(output/'parsed'),
                preview_xyz_binary64=24*preview_atoms, tni1_packet=tni1_bytes,
                preview_ccz=preview_ccz, preview_manifest=manifest_bytes,
                preview_packet_and_manifest=tni1_bytes+manifest_bytes,
                preview_ccz_and_manifest=preview_ccz+manifest_bytes)


def verify_saved_structure(directory, *, expected_source_sha256):
    """Read-only scientific verification of a separately verified, expanded artifact.

    Caller verifies archive identity/member integrity before expansion. No
    network, renderer, browser measurement, cache population or repair here.
    CCZ1 restoration, numeric codecs and error metrics remain provider APIs.
    """
    from cacherecycle import BinaryCache
    from talkcompress import pack_numeric_rows, unpack_numeric_rows, unpack_integer_rows
    from pythlib.coordinate_frames import restore_coordinate_frame
    from seqlib.structured_readers import strict_json

    root = Path(directory)

    def read(name):
        return strict_json((root/name).read_text(encoding='utf-8'))

    benchmark = read('benchmark.json')
    manifest = read('preview.json')
    stored_graph = read('graph.json')
    _require(benchmark['schema'] == 'ssis-structure-benchmark/1'
             and benchmark['source_sha256'] == expected_source_sha256
             and stored_graph['source_sha256'] == expected_source_sha256,
             'benchmark source identity mismatch')
    sizes = benchmark['sizes_bytes']
    source_key = sha256(benchmark['source'].encode()).hexdigest()
    source = BinaryCache(root/'source', max_bytes=8*1024*1024).restore_verified(
        source_key, sha256=expected_source_sha256, size=sizes['source_utf8'])
    record = dict(schema='structure-download/1', id=benchmark['id'],
                  format=benchmark['format'], source=benchmark['source'],
                  text=source.decode('utf-8'), sha256=expected_source_sha256)
    original, observations, _ = load_structure_record(record)
    packets = []

    def unpack(packet):
        packets.append(packet)
        return unpack_numeric_rows(packet)

    restored, repeated, hit = load_structure_record(
        record, cache=BinaryCache(root/'parsed', max_bytes=16*1024*1024),
        pack_rows=pack_numeric_rows, unpack_rows=unpack, require_cache_hit=True)
    _require(hit and len(packets) == 1 and original == restored and observations == repeated
             and _float_bits(original['atoms']) == _float_bits(restored['atoms'])
             and benchmark['parsed_atoms'] == len(original['atoms'])
             and benchmark['exact_max_error_angstrom'] == benchmark['exact_rms_error_angstrom'] == 0.,
             'parsed structure roundtrip mismatch')
    graph, paths = observed_structure_graph(original, observations, model=benchmark['model'])
    _require(json.loads(_json_bytes(graph)) == stored_graph
             and json.loads(_json_bytes(paths)) == read('backbone.json'),
             'authoritative graph or guides disagree with source')
    # The graph JSON must also preserve the exact binary64 coordinate bits.
    graph_bits = lambda g: b''.join(struct.pack('>ddd', *(a[k] for k in 'xyz'))
                                  for a in g['nodes'] if a['type'] == 'Atom')
    _require(graph_bits(graph) == graph_bits(stored_graph), 'graph coordinate bits changed')
    _require(manifest['unit'] == 'angstrom'
             and manifest['coordinate_status'] == 'approximate-preview'
             and manifest['step'] == benchmark['step_angstrom']
             and manifest['max_allowed_error'] == benchmark['max_allowed_error_angstrom'],
             'preview frame contract mismatch')
    digest = manifest['packet_sha256']
    packet = BinaryCache(root/'preview').restore_verified(
        digest, sha256=digest, size=manifest['packet_bytes'])
    _require((root/'preview.tni').read_bytes() == packet, 'preview packet changed')
    width, rows = unpack_integer_rows(packet)
    _require(width == manifest['rank'] and len(rows) == len(manifest['point_ids'])
             == benchmark['preview_atoms'], 'preview packet shape changed')
    points = restore_coordinate_frame(manifest['origin'], manifest['basis'], rows, step=manifest['step'])
    errors = _validate_preview(graph, manifest, read('figure.json'), read('preview-figure.json'),
                               points, benchmark['max_allowed_error_angstrom'])
    _require(all(math.isclose(errors[key], benchmark[field], rel_tol=1e-12, abs_tol=1e-12)
                 for key, field in (('max_distance', 'preview_max_error_angstrom'),
                                    ('rms_distance', 'preview_rms_error_angstrom'))),
             'benchmark preview error mismatch')
    measured = _storage_sizes(root, source_bytes=len(source), parsed_atoms=len(original['atoms']),
                              tnr1_bytes=len(packets[0]), preview_atoms=len(points),
                              tni1_bytes=len(packet), manifest_bytes=(root/'preview.json').stat().st_size)
    names = ('graph.json', 'backbone.json', 'figure.json', 'preview-figure.json',
             'preview.json', 'preview.tni', 'structure.html')
    _require(measured == sizes and
             {name: (root/name).stat().st_size for name in names} == benchmark['artifacts_bytes'],
             'benchmark storage measurements mismatch')
    return dict(schema='ssis-structure-verification/1', status='verified',
                source_sha256=expected_source_sha256, parsed_atoms=len(original['atoms']),
                preview_atoms=len(points), exact_max_error_angstrom=0.,
                exact_rms_error_angstrom=0., preview_max_error_angstrom=errors['max_distance'],
                preview_rms_error_angstrom=errors['rms_distance'], sizes_bytes=measured,
                browser_render_status='not measured or verified by this scientific adapter')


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
    seconds, packet_sizes = {}, {}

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

    def pack_rows(rows, *, columns):
        packet = timed('tnr1_pack', lambda: pack_numeric_rows(rows, columns=columns))
        packet_sizes['tnr1_packet'] = len(packet)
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

    exact = timed('report_exact_warm', lambda: build_report(record, parsed_cache=parsed_cache))
    report = timed('report_with_preview_warm', lambda: build_report(
        repeated, parsed_cache=parsed_cache, preview_options=dict(step=step, max_error=max_error)))
    _require(exact[:4] == report[:4], 'preview changed authoritative graph, guides or figure')
    graph, paths, figure, _, page, preview = report
    manifest, packet, approx_figure = preview
    ids = manifest['point_ids']
    digest = manifest['packet_sha256']
    timed('preview_ccz_write', lambda: preview_cache.__setitem__(digest, packet))
    saved = timed('preview_ccz_read', lambda: preview_cache[digest])
    _require(saved == packet and sha256(saved).hexdigest() == digest, 'preview packet changed')
    width, rows = timed('tni1_unpack', lambda: unpack_integer_rows(saved))
    _require(width == manifest['rank'] and len(rows) == len(ids), 'preview packet shape changed')
    points = timed('preview_frame_restore', lambda: restore_coordinate_frame(
        manifest['origin'], manifest['basis'], rows, step=manifest['step']))
    errors = _validate_preview(graph, manifest, figure, approx_figure, points, max_error)
    maximum, rms = errors['max_distance'], errors['rms_distance']
    _require('Plotly.newPlot' in page and 'coordinate-preview' in page, 'missing Plotly panels')

    artifacts = {'graph.json': _json_bytes(graph), 'backbone.json': _json_bytes(paths),
                 'figure.json': _json_bytes(figure), 'preview-figure.json': _json_bytes(approx_figure),
                 'preview.json': _json_bytes(manifest), 'preview.tni': packet,
                 'structure.html': page.encode('utf-8')}
    for name, content in artifacts.items():
        (output/name).write_bytes(content)
    sizes = _storage_sizes(output, source_bytes=len(raw), parsed_atoms=len(original['atoms']),
                           tnr1_bytes=packet_sizes['tnr1_packet'], preview_atoms=len(ids),
                           tni1_bytes=len(packet), manifest_bytes=len(artifacts['preview.json']))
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
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--pdb')
    mode.add_argument('--verify-directory', type=Path, help='separately verified and expanded artifact')
    parser.add_argument('--expected-source-sha256')
    parser.add_argument('--format', choices=('cif', 'pdb'), default='cif')
    parser.add_argument('--out', type=Path, help='new directory, including fresh caches')
    parser.add_argument('--preview-step', type=float, default=.01)
    parser.add_argument('--preview-max-error', type=float, default=.01)
    args = parser.parse_args()
    if args.verify_directory is not None:
        if args.expected_source_sha256 is None or args.out is not None:
            parser.error('--verify-directory requires --expected-source-sha256 and no --out')
        result = verify_saved_structure(args.verify_directory,
                                        expected_source_sha256=args.expected_source_sha256)
    else:
        if args.out is None or args.expected_source_sha256 is not None:
            parser.error('--pdb requires --out and no --expected-source-sha256')
        result = benchmark(args.pdb, args.out, format=args.format,
                           step=args.preview_step, max_error=args.preview_max_error)
    print(json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == '__main__':
    main()
