"""Compose an observed DNA/protein model from four existing repositories.

Run with explicit sibling checkouts on PYTHONPATH, as documented in
examples/structure-report.md. Input is an SSIS structure-download/1 receipt;
the example itself never fetches network data or invents coordinates.
"""
import argparse
from collections import Counter
from html import escape
import json
from pathlib import Path

from seqlib.structure_tools import parse_structure, structure_graph, structure_backbone_paths


def build_report(record, *, model=None):
    from ascii_artist import render_table
    from dragowing import structure_figure
    from pysaiyanweboo import plotly_figure, remote_scripts, render_document

    if record.get('schema') != 'structure-download/1':
        raise ValueError('expected SSIS structure-download/1')
    structure = parse_structure(record['text'], format=record['format'])
    if structure['source_sha256'] != record['sha256']:
        raise ValueError('source coordinate SHA-256 mismatch')
    graph = structure_graph(structure, model=model, cutoff=3.0, top=100)
    paths = structure_backbone_paths(graph)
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
            + plotly_figure(figure, div_id='structure', height=650)
            + f'<p>Source: {escape(str(record["source"]))} · SHA-256: '
              f'{escape(graph["source_sha256"])}</p>')
    page = render_document(title=title, trusted_html=body,
                           remote_scripts=remote_scripts('plotly.js'))
    return graph, paths, figure, table, page


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('receipt', type=Path)
    parser.add_argument('--model')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    record = json.loads(args.receipt.read_text(encoding='utf-8'))
    graph, paths, figure, table, page = build_report(record, model=args.model)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, value in (('graph.json', graph), ('backbone.json', paths), ('figure.json', figure)):
        (args.out / name).write_text(json.dumps(value, ensure_ascii=False, allow_nan=False,
                                              indent=2) + '\n', encoding='utf-8')
    (args.out / 'chains.txt').write_text(table + '\n', encoding='utf-8')
    (args.out / 'structure.html').write_text(page, encoding='utf-8')


if __name__ == '__main__':
    main()
