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


def coordinate_preview(ids, positions, *, step, basis="identity", rank=None,
                       max_error=None):
    """Approximation is delegated; original world coordinates never mutate."""
    from hashlib import sha256
    import math
    from pythlib.coordinate_frames import approximate_coordinates, restore_coordinate_frame
    from talkcompress import pack_integer_rows, unpack_integer_rows

    frame = approximate_coordinates([positions[i] for i in ids],
                                    step=step, basis=basis, rank=rank)
    if max_error is not None:
        if type(max_error) not in (int,float) or not math.isfinite(max_error) or max_error < 0:
            raise ValueError("max preview error must be finite and nonnegative")
        if frame["error"]["max_distance"] > max_error:
            raise ValueError("coordinate preview exceeds requested max error")
    packet = pack_integer_rows(frame["coefficients"], columns=frame["rank"])
    width, coefficients = unpack_integer_rows(packet)
    if width != frame["rank"] or coefficients != frame["coefficients"]:
        raise ValueError("integer frame packet failed exact roundtrip")
    restored = restore_coordinate_frame(frame["origin"], frame["basis"],
                                        coefficients, step=frame["step"])
    if len(restored) != len(ids):
        raise ValueError("coordinate frame row count mismatch")
    manifest = {k:v for k,v in frame.items() if k != "coefficients"}
    manifest.update({"unit":"angstrom", "point_ids":list(ids),
                     "coordinate_status":"approximate-preview",
                     "packet_sha256":sha256(packet).hexdigest(),
                     "packet_bytes":len(packet), "max_allowed_error":max_error})
    return manifest, packet, dict(zip(ids, restored))


def _preview_section(manifest, figure):
    from ascii_artist import render_table
    from pysaiyanweboo import plotly_figure
    errors = manifest["error"]
    table = render_table([["Basis",manifest["basis_kind"]],
                          ["Rank",manifest["rank"]],
                          ["Grid step (Å)",manifest["step"]],
                          ["Max error (Å)",f'{errors["max_distance"]:.6g}'],
                          ["RMS error (Å)",f'{errors["rms_distance"]:.6g}'],
                          ["Integer packet bytes",manifest["packet_bytes"]]],
                         headers=("Preview parameter","Value"))
    return ("<h2>Approximate preview — not authoritative coordinates</h2>"
            "<p>Do not evaluate forces or infer contacts from this view.</p>"
            f"<pre>{escape(table)}</pre>"
            + plotly_figure(figure, div_id="coordinate-preview", height=580))


def _dna_figure(model, positions, *, approximate=False):
    from dragowing import graph_figure
    ids = model["nodes"]
    backbone = model["backbone_guides"]
    pairs = model["base_pair_guides"]
    colors = {"A":"#246bce", "B":"#a74abc"}
    node_colors = [colors[i.split(":")[0]] for i in ids]
    edge_colors = [colors[a.split(":")[0]] for a,b in backbone] + ["#939ca6"]*len(pairs)
    labels = {i:f'{i} · {model["labels"][i]}' for i in ids}
    figure = graph_figure(ids, backbone+pairs, dims=3, positions=positions,
                          labels="none", node_labels=labels, node_colors=node_colors,
                          edge_colors=edge_colors,
                          title=("Approximate" if approximate else "Idealized")+" DNA residue guides")
    for trace in figure["data"]:
        if trace.get("mode") == "lines":
            trace["line"]["width"] = 4 if trace["line"]["color"] != "#939ca6" else 2
        if trace.get("ids"):
            trace["marker"]["size"] = 5
    figure["config"] = {"responsive":True,"displaylogo":False}
    return figure


def build_dna_report(sequence, *, preview_options=None):
    from seqlib.ideal_dna import ideal_dna_helix
    from ascii_artist import render_table
    from pysaiyanweboo import plotly_figure, remote_scripts, render_document

    model = ideal_dna_helix(sequence)
    figure = _dna_figure(model, model["positions"])
    table = render_table([(name, len(seq), seq[:24]+("…" if len(seq)>24 else ""))
                          for name,seq in model["sequences_5to3"].items()],
                         headers=("Strand","Residues","5′ → 3′ prefix"))
    preview = None
    body = ("<h1>Idealized DNA double helix</h1>"
            "<p>Generated from sequence without PDB. Residue guide points and base-pair guides "
            "are not atomic coordinates or chemical bonds. No vacuum calculation is implied.</p>"
            f"<pre>{escape(table)}</pre>"
            + plotly_figure(figure, div_id="structure", height=650))
    if preview_options is not None:
        manifest, packet, positions = coordinate_preview(model["nodes"], model["positions"],
                                                         **preview_options)
        preview_figure = _dna_figure(model, positions, approximate=True)
        body += _preview_section(manifest, preview_figure)
        preview = (manifest, packet, preview_figure)
    page = render_document(title="Idealized DNA", trusted_html=body,
                           remote_scripts=remote_scripts("plotly.js"))
    return model, figure, table, page, preview


def _protein_figure(model, positions, *, approximate=False):
    from dragowing import graph_figure
    colors={'N':'#246bce','C':'#7b8794','O':'#d54747','S':'#c39516'}
    figure=graph_figure(model['nodes'],model['template_bonds'],dims=3,positions=positions,
                        labels='none',node_labels=model['labels'],
                        node_colors=[colors[a['element']] for a in model['atoms']],
                        title=('Approximate' if approximate else 'Idealized')+(' protein heavy atoms' if model['schema']=='ideal-protein-heavy/1' else ' protein backbone'))
    for trace in figure['data']:
        if trace.get('ids'):
            trace['marker']['size']=4
        elif trace.get('mode')=='lines':
            trace['line']['width']=3
    figure['config']={'responsive':True,'displaylogo':False}
    return figure


def protein_schematic_figure(model, *, start=1, count=None):
    """A bounded 2D topology excerpt; display coordinates are not angstroms.

    Consume the canonical model's actual atom IDs, template edges and
    recorded formal bond orders. The local identity frame is an explicit
    display grid, not reconstructed physical geometry.
    """
    from dragowing import graph_figure
    from pythlib.coordinate_frames import restore_coordinate_frame
    if model.get('schema') not in ('ideal-protein-backbone/1', 'ideal-protein-heavy/1'):
        raise ValueError('ideal protein model required')
    total = len(model['sequence'])
    if type(start) is not int or not 1 <= start <= total:
        raise ValueError('start must be a valid 1-based residue index')
    count = min(3, total - start + 1) if count is None else count
    if type(count) is not int or not 1 <= count <= min(12, total - start + 1):
        raise ValueError('count must select 1..12 available residues')
    offsets = {'N': (0, 4), 'CA': (20, -10), 'C': (40, 4), 'O': (50, 25)}
    colors = {'N': '#246bce', 'C': '#7b8794', 'O': '#d54747'}
    atoms = [a for a in model['atoms'] if a['name'] in offsets
             and start <= int(a['residue_id']) < start + count]
    nodes = [a['id'] for a in atoms]
    coefficients = [[66 * (int(a['residue_id']) - start) + offsets[a['name']][0],
                     offsets[a['name']][1]] for a in atoms]
    frame = {'origin': [0., 0.], 'basis': [[1., 0.], [0., 1.]], 'step': .05,
             'coefficients': coefficients}
    positions = dict(zip(nodes, restore_coordinate_frame(**frame), strict=True))
    by_id = {a['id']: a for a in atoms}
    selected = set(nodes)
    bonds = [list(e) for e in model['template_bonds'] if set(e) <= selected]
    # Only expand the formal carbonyl depiction for drawing. The source graph
    # retains one unique edge per bonded pair; do not feed the expanded edges
    # to scientific computations.
    details = {frozenset(d['atoms']): d for d in model['template_bond_details']}
    bond_details = [details[frozenset(edge)] for edge in bonds]
    # Delocalized/aromatic orders remain explicit metadata; no guessed
    # multiplicity. The parallel graph routes are only a drawing convention.
    orders = [{'SING': 1, 'DOUB': 2, 'TRIP': 3}.get(d['order'], 1) for d in bond_details]
    display_edges = [e for e, order in zip(bonds, orders) for _ in range(order)]
    figure = graph_figure(nodes, display_edges, dims=2, positions=positions,
                          node_labels={a['id']: 'Cα' if a['name'] == 'CA' else a['name']
                                       for a in atoms},
                          node_colors=[colors[a['element']] for a in atoms],
                          title='Protein backbone — schematic (not a fold)')
    marks = next(t for t in figure['data'] if t.get('ids'))
    marks.update(textposition='middle center', textfont={'color': '#ffffff', 'size': 12},
                 hovertext=[model['labels'][a['id']] for a in atoms],
                 hovertemplate='%{hovertext}<extra></extra>')
    marks['marker'].update(size=32, line={'width': 0})
    figure['layout'].update(meta={'coordinate_status': 'schematic',
                                  'residue_start': start, 'residue_count': count,
                                  'template_bonds': bonds, 'formal_display_orders': orders,
                                  'template_bond_details': bond_details,
                                  'display_frame': frame},
                            margin={'l': 20, 'r': 20, 't': 60, 'b': 20},
                            annotations=[{'x': positions[f'A:{i}:CA'][0], 'y': -1.1,
                                          'text': f"{by_id[f'A:{i}:CA']['residue']} {i}",
                                          'showarrow': False}
                                         for i in range(start, start + count)])
    figure['layout']['xaxis']['range'] = [-.65, max(p[0] for p in positions.values()) + .65]
    figure['layout']['yaxis']['range'] = [-1.5, 1.85]
    figure['config'] = {'responsive': True, 'displaylogo': False}
    return figure


def build_protein_report(sequence, *, preview_options=None, littlebit_rank=None,
                         littlebit_max_error=None, ccd_bank=None):
    from seqlib.ideal_protein import ideal_protein_backbone
    from ascii_artist import render_table
    from pysaiyanweboo import plotly_figure, remote_scripts, render_document
    if ccd_bank is None:
        model=ideal_protein_backbone(sequence)
    else:
        from seqlib.protein_templates import ideal_protein_heavy
        model=ideal_protein_heavy(sequence,ccd_bank)
    heavy=ccd_bank is not None
    figure=_protein_figure(model,model['positions'])
    rows=[['Residues',len(sequence)],['Modeled backbone atoms',4*len(sequence)],
          ['Template bonds',len(model['template_bonds'])]]
    if heavy:
        rows += [['Modeled side-chain heavy atoms',len(model['nodes'])-4*len(sequence)],
                 ['H / OXT','Not generated'],
                 ['Max anchor residual (Å)',max(d['anchor_max_error_angstrom'] for d in model['placement_diagnostics'])],
                 ['Max bond residual (Å)',max(d['bond_max_deviation_angstrom'] for d in model['placement_diagnostics'])]]
        description=('Sequence-derived backbone and CCD side-chain initial geometry, not a predicted fold, '
                     'relaxed all-atom structure or experimental result.')
    else:
        rows += [['Side chains / H / OXT','Not generated']]
        description=('Sequence-derived N/CA/C/O starting geometry, not a predicted fold, '
                     'all-atom structure, or experimental result.')
    table=render_table(rows,headers=('Protein template','Value'))
    title='Idealized protein heavy atoms' if heavy else 'Idealized protein backbone'
    body=(f'<h1>{title}</h1><p>{description}</p>'
          f'<pre>{escape(table)}</pre>'+plotly_figure(figure,div_id='structure',height=650))
    schematic = protein_schematic_figure(model)
    body += ('<h2>Protein backbone schematic</h2>'
             '<p>First up to three residues; schematic layout, not a projection of '
             'atomic coordinates or a predicted fold. C=O is a formal depiction. '
             'Side chains, H and terminal OXT are omitted.</p>'
             + plotly_figure(schematic, div_id='protein-schematic', height=320))
    preview=None
    if preview_options is not None:
        manifest,packet,positions=coordinate_preview(model['nodes'],model['positions'],**preview_options)
        preview_figure=_protein_figure(model,positions,approximate=True)
        body+=_preview_section(manifest,preview_figure)
        preview=(manifest,packet,preview_figure)
    if littlebit_rank is not None:
        from pythlib.coordinate_frames import littlebit_coordinate_preview
        candidate=littlebit_coordinate_preview([model['positions'][i] for i in model['nodes']],
                                               rank=littlebit_rank,max_error=littlebit_max_error)
        candidate['point_ids']=model['nodes'][:]
        candidate['unit']='angstrom'
        positions=dict(zip(model['nodes'],candidate['positions']))
        errors=candidate['error']
        summary=render_table([['Rank',littlebit_rank],['Max error (Å)',errors['max_distance']],
                              ['RMS error (Å)',errors['rms_distance']]],
                             headers=('LittleBit candidate','Value'))
        body+=('<h2>LittleBit candidate — lossy</h2><p>No force or fold inference.</p>'
               f'<pre>{escape(summary)}</pre>'
               +plotly_figure(_protein_figure(model,positions,approximate=True),
                             div_id='littlebit-preview',height=580))
        model['littlebit_preview']=candidate
    page=render_document(title='Idealized protein',trusted_html=body,
                         remote_scripts=remote_scripts('plotly.js'))
    return model,figure,table,page,preview


def build_report(record, *, model=None, parameters=None, allow_partial=False,
                 parsed_cache=None, preview_options=None):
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
    preview = None
    if preview_options is not None:
        atoms = [a for a in graph['nodes'] if a['type'] == 'Atom']
        ids = [a['id'] for a in atoms]
        points = {a['id']:[a[k] for k in 'xyz'] for a in atoms}
        manifest, packet, positions = coordinate_preview(ids, points, **preview_options)
        # Do not attach original contact geometry to approximate points.
        preview_graph = {**graph,
                         'nodes':[dict(a, **dict(zip('xyz',positions[a['id']])))
                                  if a['type']=='Atom' else a for a in graph['nodes']],
                         'edges':[edge for edge in graph['edges'] if edge['relation']!='nearAtom'],
                         'contact_count':0}
        preview_figure = structure_figure(preview_graph, group_by='chain', backbone_paths=paths)
        preview_figure['layout']['title'] = {'text':'Approximate coordinates — guides only'}
        body += _preview_section(manifest, preview_figure)
        preview = (manifest, packet, preview_figure)
    page = render_document(title=title, trusted_html=body,
                           remote_scripts=remote_scripts('plotly.js'))
    return graph, paths, figure, table, page, preview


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
    inputs.add_argument('--dna', help='generate an ideal DNA residue guide from uppercase sequence')
    inputs.add_argument('--protein', help='generate ideal peptide backbone from sequence')
    inputs.add_argument('--protein-fasta', type=Path, help='generate ideal backbone from one FASTA record')
    ccd=parser.add_mutually_exclusive_group()
    ccd.add_argument('--ccd-bank', type=Path, help='prepared canonical CCD bank JSON')
    ccd.add_argument('--fetch-ccd', action='store_true', help='explicitly acquire/cache canonical CCD reference templates')
    parser.add_argument('--cache', type=Path, default=Path('.cache/structures'))
    parser.add_argument('--format', choices=('cif', 'pdb'), default='cif')
    parser.add_argument('--offline', action='store_true')
    parser.add_argument('--parameters', type=Path, help='explicit vacuum-forcefield/1')
    parser.add_argument('--allow-partial', action='store_true', help='evaluate the explicitly parameterized observed subset only')
    parser.add_argument('--model')
    parser.add_argument('--preview-step', type=float, help='explicit approximate grid in Å')
    parser.add_argument('--preview-basis', choices=('identity','svd'), default='identity')
    parser.add_argument('--preview-rank', type=int)
    parser.add_argument('--preview-max-error', type=float, help='reject preview above this max distance in Å')
    parser.add_argument('--littlebit-rank', type=int, help='explicit lossy candidate for protein template')
    parser.add_argument('--littlebit-max-error', type=float)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.preview_step is None and (args.preview_basis!='identity' or args.preview_rank is not None
                                      or args.preview_max_error is not None):
        parser.error('preview basis/rank/error require --preview-step')
    preview_options = (dict(step=args.preview_step,basis=args.preview_basis,
                            rank=args.preview_rank,max_error=args.preview_max_error)
                       if args.preview_step is not None else None)
    protein_requested=args.protein is not None or args.protein_fasta is not None
    if args.littlebit_rank is not None and not protein_requested:
        parser.error('--littlebit-rank currently requires --protein or --protein-fasta')
    if args.littlebit_max_error is not None and args.littlebit_rank is None:
        parser.error('--littlebit-max-error requires --littlebit-rank')
    if (args.ccd_bank or args.fetch_ccd) and not protein_requested:
        parser.error('CCD templates require a protein sequence input')
    littlebit=None
    if protein_requested:
        if args.parameters or args.allow_partial or args.model or (args.offline and not args.fetch_ccd):
            parser.error('ideal protein is not a parameterized atomic model; offline requires --fetch-ccd')
        from seqlib.ideal_protein import read_protein_fasta
        sequence=args.protein if args.protein is not None else read_protein_fasta(args.protein_fasta)
        bank=None
        if args.ccd_bank:
            from seqlib.protein_templates import read_template_bank
            bank=read_template_bank(args.ccd_bank)
        elif args.fetch_ccd:
            from cacherecycle import BinaryCache
            from seqlib.protein_templates import acquire_template_bank, MAX_CCD_BYTES
            bank=acquire_template_bank(cache=BinaryCache(args.cache/'ccd',max_bytes=MAX_CCD_BYTES),
                                       offline=args.offline)
        graph,figure,table,page,preview=build_protein_report(
            sequence,preview_options=preview_options,littlebit_rank=args.littlebit_rank,
            littlebit_max_error=args.littlebit_max_error,ccd_bank=bank)
        littlebit=graph.pop('littlebit_preview',None)
        paths=graph['backbone_guides']
        observations=evaluation=None
    elif args.dna is not None:
        if args.parameters or args.allow_partial or args.model or args.offline:
            parser.error('--dna generates a residue guide, not an observed or parameterized atomic model')
        graph, figure, table, page, preview = build_dna_report(args.dna, preview_options=preview_options)
        paths = graph['backbone_guides']
        observations = evaluation = None
    else:
        parsed_cache = None
        if args.pdb:
            from cacherecycle import BinaryCache
            parsed_cache = BinaryCache(args.cache / 'parsed', max_bytes=16*1024*1024)
            record = acquire_pdb(args.pdb, BinaryCache(args.cache, max_bytes=8*1024*1024),
                                 offline=args.offline, format=args.format)
        else:
            record = json.loads(args.receipt.read_text(encoding='utf-8'))
        parameters = json.loads(args.parameters.read_text(encoding='utf-8')) if args.parameters else None
        graph, paths, figure, table, page, preview = build_report(
            record, model=args.model, parameters=parameters, allow_partial=args.allow_partial,
            parsed_cache=parsed_cache, preview_options=preview_options)
        observations = graph.pop('observations')
        evaluation = graph.pop('vacuum_evaluation', None)
    args.out.mkdir(parents=True, exist_ok=True)

    def save(name, value):
        target = args.out / name
        if value is None:
            target.unlink(missing_ok=True)
        else:
            target.write_text(json.dumps(value,ensure_ascii=False,allow_nan=False,indent=2)+'\n',
                              encoding='utf-8')

    for name, value in (('graph.json',graph),('backbone.json',paths),('figure.json',figure),
                        ('observations.json',observations),('vacuum.json',evaluation)):
        save(name,value)
    save('littlebit.json',littlebit)
    if preview is not None:
        from cacherecycle import BinaryCache
        manifest, packet, preview_figure = preview
        cache = BinaryCache(args.cache/'preview')
        cache[manifest['packet_sha256']] = packet
        save('preview.json', manifest)
        save('preview-figure.json', preview_figure)
        (args.out/'preview.tni').write_bytes(packet)
    else:
        save('preview.json',None)
        save('preview-figure.json',None)
        (args.out/'preview.tni').unlink(missing_ok=True)
    (args.out/'chains.txt').write_text(table+'\n',encoding='utf-8')
    (args.out/'structure.html').write_text(page,encoding='utf-8')


if __name__ == '__main__':
    main()
