"""Compose an observed DNA/protein model using existing repositories.

Run with explicit sibling checkouts on PYTHONPATH, as documented in
examples/structure-report.md. Input is an SSIS structure-download/1 receipt
or an explicitly requested PDB ID using the existing SSIS acquisition client.
No invented coordinates.
"""
import argparse
from collections import Counter
from html import escape
import json
from pathlib import Path

from seqlib.structure_tools import structure_graph, structure_backbone_paths
from seqlib.structure_cache import load_structure_record


def build_report(record, *, model=None, parameters=None, allow_partial=False,
                 parsed_cache=None):
    from ascii_artist import render_table
    from dragowing import structure_figure
    from pysaiyanweboo import plotly_figure, remote_scripts, render_document

    codecs = {}
    if parsed_cache is not None:
        from talkcompress import pack_numeric_rows, unpack_numeric_rows
        codecs = dict(pack_rows=pack_numeric_rows, unpack_rows=unpack_numeric_rows)
    structure, observations, _cache_hit = load_structure_record(
        record, cache=parsed_cache, **codecs)
    graph = structure_graph(structure, model=model, cutoff=3.0, top=100)
    zero = {(a['model'], a['source_atom_id'], a['chain'], a['residue_id'], a['name'], a['altloc'])
            for a in observations['zero_occupancy_atoms']}
    unknown = {(a['model'], a['source_atom_id'], a['chain'], a['residue_id'], a['name'], a['altloc'])
               for a in observations['unknown_occupancy_atoms']}
    for atom in graph['nodes']:
        if atom['type'] != 'Atom':
            continue
        identity = tuple(atom[k] for k in ('model', 'source_atom_id', 'chain', 'residue_id', 'name', 'altloc'))
        if identity in zero:
            atom['observation_status'] = 'zero-occupancy'
        elif identity in unknown:
            atom['observation_status'] = 'unknown-occupancy'
    paths = structure_backbone_paths(graph)
    evaluation = None
    if parameters is not None:
        from seqlib.vacuum_model import vacuum_evaluate
        if observations['zero_occupancy_atoms'] or observations['unknown_occupancy_atoms']:
            raise ValueError('resolve zero/unknown occupancy before vacuum evaluation')
        if observations['declarations'] and not allow_partial:
            raise ValueError('deposited missingness records require review; use --allow-partial for the observed subset')
        evaluation = vacuum_evaluate(structure, parameters, model=graph['model'])
        evaluation['observation_scope'] = 'explicit parameterized observed atoms only; no reconstruction'
    graph['observations'] = observations
    if evaluation is not None:
        graph['vacuum_evaluation'] = evaluation
    figure = structure_figure(graph, group_by='chain', backbone_paths=paths)
    atom_counts = Counter(a['chain'] for a in graph['nodes'] if a['type'] == 'Atom')
    guide_counts = Counter((p['chain'], p['kind']) for p in paths for _ in p['atom_ids'])
    for trace in figure['data']:
        trace['visible'] = True if trace.get('meta', {}).get('kind') else 'legendonly'

    def visibility(kind=None, atoms=False):
        return [True if ((atoms and trace.get('mode') == 'markers')
                         or (trace.get('meta', {}).get('kind') is not None
                             and (kind is None or trace['meta']['kind'] == kind)))
                else 'legendonly' for trace in figure['data']]

    buttons = [dict(label='All polymer guides', method='restyle',
                    args=[{'visible': visibility()}])]
    for kind in ('dna', 'rna', 'protein'):
        if any(p['kind'] == kind for p in paths):
            buttons.append(dict(label=kind.upper() + ' only', method='restyle',
                                args=[{'visible': visibility(kind)}]))
    buttons.append(dict(label='All atoms + guides', method='restyle',
                        args=[{'visible': visibility(atoms=True)}]))
    figure['layout']['updatemenus'] = [dict(buttons=buttons, x=0, y=1.15,
                                           xanchor='left', yanchor='top')]
    figure['layout']['margin'] = dict(t=110, b=10, l=10, r=10)
    figure['config'] = {'responsive': True, 'displaylogo': False}
    rows = [(chain or '_', atom_counts[chain],
             ', '.join(f'{kind}: {count}' for (c, kind), count in sorted(guide_counts.items())
                       if c == chain) or '—') for chain in sorted(atom_counts)]
    table = render_table(rows, headers=('Chain', 'Atoms', 'Guide points'))
    title = 'Observed structure · ' + str(record['id'])
    body = (f'<h1>{escape(title)}</h1>'
            '<p>Rotate, zoom and select chains using the Plotly legend. '
            'Guides use measured C-alpha or sugar C4-prime positions, not inferred bonds, '
            'base pairs or secondary-structure ribbons. Contacts are geometric candidates.</p>'
            f'<pre>{escape(table)}</pre>'
            f'<p>Missingness declaration records: {len(observations["declarations"])}; '
            f'zero occupancy atom rows: {len(observations["zero_occupancy_atoms"])}; '
            f'unknown occupancy rows: {len(observations["unknown_occupancy_atoms"])}. '
            'See observations.json. Zero or unknown occupancy points are not used as guides. '
            'Atom view includes deposited points, not necessarily observed atoms.</p>'
            + ('<p>Vacuum calculation: explicit parameterized observed subset.</p>' if evaluation is not None else '<p>Vacuum calculation: not requested.</p>')
            + plotly_figure(figure, div_id='structure', height=650)
            + f'<p>Source: {escape(str(record["source"]))} · SHA-256: '
              f'{escape(graph["source_sha256"])}</p>')
    page = render_document(title=title, trusted_html=body,
                           remote_scripts=remote_scripts('plotly.js'))
    return graph, paths, figure, table, page


def acquire_pdb(identifier, cache, *, offline=False, format='cif'):
    from seqlib.acquisition import Client
    def unavailable(*args, **kwargs):
        raise ValueError('offline structure cache miss')
    client = Client(cache=cache, **({'transport': unavailable} if offline else {}))
    return client.structure(identifier, format=format)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('receipt', nargs='?', type=Path)
    inputs.add_argument('--pdb')
    parser.add_argument('--cache', type=Path, default=Path('.cache/structures'))
    parser.add_argument('--format', choices=('cif', 'pdb'), default='cif')
    parser.add_argument('--offline', action='store_true')
    parser.add_argument('--parameters', type=Path, help='explicit vacuum-forcefield/1')
    parser.add_argument('--allow-partial', action='store_true', help='evaluate the explicitly parameterized observed subset only')
    parser.add_argument('--model')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    parsed_cache = None
    if args.pdb:
        from cacherecycle import BinaryCache
        parsed_cache = BinaryCache(args.cache / 'parsed', max_bytes=16*1024*1024)
        record = acquire_pdb(args.pdb, BinaryCache(args.cache, max_bytes=8*1024*1024),
                             offline=args.offline, format=args.format)
    else:
        record = json.loads(args.receipt.read_text(encoding='utf-8'))
    parameters = json.loads(args.parameters.read_text(encoding='utf-8')) if args.parameters else None
    graph, paths, figure, table, page = build_report(record, model=args.model,
                                                   parameters=parameters, allow_partial=args.allow_partial,
                                                   parsed_cache=parsed_cache)
    observations = graph.pop('observations')
    evaluation = graph.pop('vacuum_evaluation', None)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, value in (('graph.json', graph), ('backbone.json', paths), ('figure.json', figure), ('observations.json', observations)):
        (args.out / name).write_text(json.dumps(value, ensure_ascii=False, allow_nan=False,
                                              indent=2) + '\n', encoding='utf-8')
    if evaluation is not None:
        (args.out / 'vacuum.json').write_text(json.dumps(evaluation, ensure_ascii=False, allow_nan=False, indent=2) + '\n', encoding='utf-8')
    else:
        (args.out / 'vacuum.json').unlink(missing_ok=True)
    (args.out / 'chains.txt').write_text(table + '\n', encoding='utf-8')
    (args.out / 'structure.html').write_text(page, encoding='utf-8')


if __name__ == '__main__':
    main()
