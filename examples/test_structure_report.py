"""Opt-in integration test with the real sibling APIs and synthetic PDB."""
import hashlib
import unittest

from structure_report import (build_report, acquire_pdb, build_dna_report,
                              build_protein_report, protein_schematic_figure)


def pdb_line(i, atom, res, chain, number, x, y):
    return (f'ATOM  {i:5d} {atom:^4s} {res:>3s} {chain}{number:4d}    '
            f'{x:8.3f}{y:8.3f}{0.:8.3f}{1.:6.2f}{20.:6.2f}          {"C":>2s}')


class StructureReportTest(unittest.TestCase):
    def test_four_provider_report(self):
        data = '\n'.join([pdb_line(1, 'CA', 'ALA', 'A', 1, 0., 0.),
                          pdb_line(2, 'CA', 'GLY', 'A', 2, 3.8, 0.),
                          pdb_line(3, "C4'", 'DA', 'E', 1, 0., 5.),
                          pdb_line(4, "C4'", 'DT', 'E', 2, 6., 5.),
                          pdb_line(5, "C4'", 'DT', 'F', 1, 0., 9.),
                          pdb_line(6, "C4'", 'DA', 'F', 2, 6., 9.)]) + '\n'
        record = dict(schema='structure-download/1', id='synthetic', format='pdb',
                      text=data, source='fixture', sha256=hashlib.sha256(data.encode()).hexdigest())
        graph, paths, figure, table, page, preview = build_report(record)
        self.assertIsNone(preview)
        self.assertEqual(graph['source_sha256'], record['sha256'])
        self.assertEqual([p['atom_ids'] for p in paths],
                         [['a0', 'a1'], ['a2', 'a3'], ['a4', 'a5']])
        self.assertIn('Guide points', table)
        self.assertIn('Plotly.newPlot', page)
        self.assertEqual([b['label'] for b in figure['layout']['updatemenus'][0]['buttons']],
                         ['All polymer guides', 'DNA only',
                          'PROTEIN only', 'All atoms + guides'])
        self.assertEqual({t['meta']['chain'] for t in figure['data'] if t.get('meta', {}).get('kind')},
                         {'A', 'E', 'F'})
        with self.assertRaises(ValueError):
            build_report(dict(record, sha256='wrong'))


    def test_offline_cache_hit_and_miss(self):
        from cacherecycle import BinaryCache
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as root:
            cache = BinaryCache(root)
            url = 'https://files.rcsb.org/download/3KMD.cif'
            cache[hashlib.sha256(url.encode()).hexdigest()] = b'data_fixture\n'
            result = acquire_pdb('3KMD', cache, offline=True)
            self.assertEqual(result['text'], 'data_fixture\n')
            with self.assertRaises(ValueError):
                acquire_pdb('1CRN', cache, offline=True)


    def test_explicit_vacuum_and_missingness_gate(self):
        lines = [pdb_line(1, 'CA', 'ALA', 'A', 1, 0., 0.),
                 pdb_line(2, 'CA', 'GLY', 'A', 2, 3.8, 0.)]
        def receipt(text):
            return dict(schema='structure-download/1', id='synthetic',
                        format='pdb', text=text, source='fixture',
                        sha256=hashlib.sha256(text.encode()).hexdigest())
        parameters = dict(schema='vacuum-forcefield/1', sites=[
            dict(atom_id='1', charge_e=0.1, sigma_nm=0.3, epsilon_kj_mol=0.),
            dict(atom_id='2', charge_e=-0.1, sigma_nm=0.3, epsilon_kj_mol=0.),
        ])
        record = receipt('\n'.join(lines) + '\n')
        graph, *_ = build_report(record, parameters=parameters)
        evaluation = graph['vacuum_evaluation']
        self.assertAlmostEqual(evaluation['energy_kj_mol']['total'],
                               -138.935458 * 0.01 / 0.38)
        self.assertIn('observed atoms only', evaluation['observation_scope'])
        partial = receipt('REMARK 465     GLY A   3\n' + record['text'])
        with self.assertRaisesRegex(ValueError, 'missingness'):
            build_report(partial, parameters=parameters)
        graph, *_ = build_report(partial, parameters=parameters, allow_partial=True)
        self.assertIn('vacuum_evaluation', graph)
        zero_line = lines[0][:54] + '  0.00' + lines[0][60:]
        zero = receipt(zero_line + '\n' + lines[1] + '\n')
        graph, paths, *_ = build_report(zero)
        self.assertEqual([p['atom_ids'] for p in paths], [['a1']])
        self.assertEqual(graph['observations']['zero_occupancy_atoms'][0]['source_atom_id'], '1')
        with self.assertRaisesRegex(ValueError, 'occupancy'):
            build_report(zero, parameters=parameters, allow_partial=True)


    def test_parsed_cache_reuses_exact_numeric_rows_without_reparse(self):
        from cacherecycle import BinaryCache
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        source = '\n'.join([pdb_line(1, 'CA', 'ALA', 'A', 1, -0., 0.),
                            pdb_line(2, 'CA', 'GLY', 'A', 2, 3.8, 0.)]) + '\n'
        record = dict(schema='structure-download/1', id='fixture', format='pdb',
                      text=source, source='fixture',
                      sha256=hashlib.sha256(source.encode()).hexdigest())
        with TemporaryDirectory() as root:
            cache = BinaryCache(root)
            initial = build_report(record, parsed_cache=cache)
            with patch('seqlib.structure_cache.parse_structure', side_effect=AssertionError('reparse')), \
                    patch('seqlib.structure_cache.structure_observations', side_effect=AssertionError('rescan')):
                repeated = build_report(record, parsed_cache=cache)
            self.assertEqual(initial, repeated)
            with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
                build_report(dict(record, sha256='wrong'), parsed_cache=cache)


    def test_ideal_dna_preview_preserves_topology_and_integer_packet(self):
        from talkcompress import unpack_integer_rows
        from pythlib.coordinate_frames import restore_coordinate_frame
        from hashlib import sha256
        import math
        model, figure, table, page, preview = build_dna_report(
            'ACGTACGT', preview_options=dict(step=.01,max_error=.01))
        self.assertEqual(model['coordinate_status'],'idealized')
        self.assertEqual(model['sequences_5to3']['B'],'ACGTACGT')
        manifest, packet, approximate = preview
        self.assertEqual(manifest['packet_sha256'],sha256(packet).hexdigest())
        width, rows = unpack_integer_rows(packet)
        self.assertEqual(width,3)
        self.assertEqual(manifest['point_ids'],model['nodes'])
        restored = restore_coordinate_frame(manifest['origin'],manifest['basis'],
                                            rows,step=manifest['step'])
        original = [model['positions'][i] for i in model['nodes']]
        self.assertLessEqual(max(math.dist(a,b) for a,b in zip(original,restored)),.01)
        marks = next(t for t in approximate['data'] if t.get('ids'))
        self.assertEqual(marks['ids'],model['nodes'])
        self.assertEqual(list(zip(marks['x'],marks['y'],marks['z'])),list(map(tuple,restored)))
        def edges(spec):
            return [e for trace in spec['data'] if trace.get('mode')=='lines'
                    for e in trace['meta']['edges']]
        self.assertCountEqual(edges(figure),model['backbone_guides']+model['base_pair_guides'])
        self.assertEqual(edges(figure),edges(approximate))
        self.assertIn('Approximate preview',page)
        self.assertIn('not atomic coordinates',page)
        self.assertIn('Strand',table)
        with self.assertRaisesRegex(ValueError,'exceeds requested max error'):
            build_dna_report('ACGT',preview_options=dict(step=.1,max_error=0))

    def test_coordinate_preview_uses_provider_error_gate_before_packing(self):
        from unittest.mock import patch
        from structure_report import coordinate_preview
        from pythlib.coordinate_frames import approximate_coordinates

        ids = ["a", "b"]
        positions = {"a": [0., 0.], "b": [1., 1.]}
        before = {key: row[:] for key, row in positions.items()}
        with patch("pythlib.coordinate_frames.approximate_coordinates",
                   wraps=approximate_coordinates) as provider:
            with patch("talkcompress.pack_integer_rows") as pack:
                with self.assertRaisesRegex(ValueError, "exceeds requested max error"):
                    coordinate_preview(ids, positions, step=1., rank=1, max_error=0.)
                pack.assert_not_called()
            provider.assert_called_once_with([positions[key] for key in ids],
                                             step=1., basis="identity", rank=1, max_error=0.)
        manifest, packet, restored = coordinate_preview(ids, positions, step=1., rank=1, max_error=1.)
        self.assertEqual(manifest["error"]["max_distance"], 1.)
        self.assertEqual(manifest["max_allowed_error"], 1.)
        self.assertTrue(packet)
        self.assertEqual(restored, {"a": [0., 0.], "b": [1., 0.]})
        self.assertEqual(positions, before)

    def test_observed_preview_leaves_source_and_vacuum_unchanged(self):
        source = '\n'.join([pdb_line(1,'CA','ALA','A',1,.123,0.),
                            pdb_line(2,'CA','GLY','A',2,3.923,0.)])+'\n'
        record = dict(schema='structure-download/1',id='fixture',format='pdb',
                      text=source,source='fixture',sha256=hashlib.sha256(source.encode()).hexdigest())
        params = dict(schema='vacuum-forcefield/1',sites=[
            dict(atom_id='1',charge_e=.1,sigma_nm=.3,epsilon_kj_mol=0.),
            dict(atom_id='2',charge_e=-.1,sigma_nm=.3,epsilon_kj_mol=0.)])
        original = build_report(record,parameters=params)
        observed = build_report(record,parameters=params,preview_options=dict(step=.1))
        self.assertEqual(original[:4],observed[:4])
        manifest, packet, figure = observed[-1]
        self.assertEqual(manifest['point_ids'],['a0','a1'])
        self.assertGreater(manifest['error']['max_distance'],0.)
        self.assertIn('Approximate',figure['layout']['title']['text'])


    def test_protein_template_geometry_and_preview(self):
        import math
        from seqlib.ideal_protein import ideal_protein_backbone, BACKBONE_TEMPLATE
        model,figure,table,page,preview=build_protein_report(
            'AGP',preview_options=dict(step=.01,max_error=.01),littlebit_rank=1)
        self.assertEqual(len(model['nodes']),12)
        self.assertEqual(len(model['template_bonds']),11)
        self.assertEqual(len(model['backbone_guides']),2)
        self.assertEqual(model['coordinate_status'],'idealized')
        self.assertEqual([a['residue'] for a in model['atoms'][::4]],['ALA','GLY','PRO'])
        for i in range(1,4):
            positions=model['positions']
            for first,last,key in (('N','CA','N_CA'),('CA','C','CA_C'),('C','O','C_O')):
                self.assertAlmostEqual(math.dist(positions[f'A:{i}:{first}'],positions[f'A:{i}:{last}']),BACKBONE_TEMPLATE[key])
            if i>1:
                self.assertAlmostEqual(math.dist(positions[f'A:{i-1}:C'],positions[f'A:{i}:N']),BACKBONE_TEMPLATE['C_N'])
        self.assertEqual(model['positions'],ideal_protein_backbone('AGP')['positions'])
        self.assertEqual(preview[0]['point_ids'],model['nodes'])
        self.assertLessEqual(preview[0]['error']['max_distance'],.01)
        self.assertEqual(model['littlebit_preview']['point_ids'],model['nodes'])
        self.assertIn('not a predicted fold',page)
        self.assertIn('LittleBit candidate',page)
        self.assertIn('Side chains',table)
        for bad in ('','AX','agp'):
            with self.assertRaises(ValueError):
                ideal_protein_backbone(bad)
        with self.assertRaises(ValueError):
            ideal_protein_backbone('AGP',phi_deg=[-60.])

    def test_protein_schematic_reuses_template_topology(self):
        from copy import deepcopy
        import json
        from seqlib.ideal_protein import ideal_protein_backbone
        model = ideal_protein_backbone('AGPV')
        original = deepcopy(model)
        spec = protein_schematic_figure(model)
        self.assertEqual(model, original)
        self.assertEqual(json.loads(json.dumps(spec, allow_nan=False)), spec)
        self.assertEqual(spec['layout']['meta']['coordinate_status'], 'schematic')
        marks = next(t for t in spec['data'] if t.get('ids'))
        self.assertEqual(marks['ids'], model['nodes'][:12])
        self.assertEqual(marks['text'], ['N', 'Cα', 'C', 'O'] * 3)
        self.assertEqual([a['text'] for a in spec['layout']['annotations']],
                         ['ALA 1', 'GLY 2', 'PRO 3'])
        meta = spec['layout']['meta']
        bonds = [e for e in model['template_bonds'] if set(e) <= set(marks['ids'])]
        self.assertEqual(meta['template_bonds'], bonds)
        self.assertEqual(len(bonds), 11)
        self.assertIn(['A:1:C', 'A:2:N'], bonds)
        self.assertIn(['A:2:C', 'A:3:N'], bonds)
        self.assertEqual(meta['formal_display_orders'].count(2), 3)
        self.assertEqual(meta['template_bond_details'], [
            d for d in model['template_bond_details'] if set(d['atoms']) <= set(marks['ids'])])
        self.assertEqual([d['atoms'] for d in model['template_bond_details']], model['template_bonds'])
        from pythlib.coordinate_frames import restore_coordinate_frame
        frame = meta['display_frame']
        self.assertEqual(frame['basis'], [[1., 0.], [0., 1.]])
        self.assertEqual(restore_coordinate_frame(**frame), [list(p) for p in zip(marks['x'], marks['y'])])
        display = [e for t in spec['data'] if t.get('mode') == 'lines'
                   for e in t['meta']['edges']]
        self.assertEqual(len(display), 14)
        self.assertCountEqual(display, [e for e, order in zip(bonds, meta['formal_display_orders'])
                                        for _ in range(order)])
        self.assertEqual(marks['type'], 'scatter')
        self.assertEqual(marks['x'][:4], [0., 1., 2., 2.5])
        self.assertNotEqual(list(zip(marks['x'], marks['y'])),
                            [model['positions'][i][:2] for i in marks['ids']])
        tail = protein_schematic_figure(model, start=4)
        self.assertEqual(tail['layout']['meta']['residue_count'], 1)
        self.assertEqual(tail['layout']['meta']['template_bonds'], model['template_bonds'][-4:-1])
        for kwargs in ({'start': 0}, {'start': 5}, {'count': 0},
                       {'start': 4, 'count': 2}, {'count': True}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                protein_schematic_figure(model, **kwargs)
        _, _, _, page, _ = build_protein_report('AGP')
        self.assertIn('protein-schematic', page)
        self.assertIn('schematic layout, not a projection', page)

    def test_p53_full_sequence_as_initial_backbone(self):
        from pathlib import Path
        from seqlib.ideal_protein import ideal_protein_backbone,read_protein_fasta
        sequence=read_protein_fasta(Path(__file__).with_name('p53-canonical.fasta'))
        self.assertEqual(len(sequence),393)
        model=ideal_protein_backbone(sequence)
        self.assertEqual(model['sequence_sha256'],'e3ca60f18e3b6e98986ad6749215ee3b7a3abc09c191675213d1f243c035c9a3')
        self.assertEqual(len(model['nodes']),1572)
        self.assertEqual(len(model['template_bonds']),1571)
        self.assertEqual(len(model['backbone_guides']),392)

    def test_missing_carbonyl_is_candidate_only(self):
        import math
        from copy import deepcopy
        from seqlib.ideal_protein import ideal_protein_backbone,propose_missing_backbone_oxygen
        model=ideal_protein_backbone('AG')
        graph=dict(schema='structure-graph/1',unit='angstrom',model='1',
                   source_sha256='fixture',nodes=[])
        for atom in model['atoms']:
            if atom['id']=='A:1:O':
                continue
            graph['nodes'].append(dict(atom,type='Atom',model='1',source_atom_id=atom['id'],
                                       altloc='',hetero=False,**dict(zip('xyz',model['positions'][atom['id']]))))
        observations=dict(schema='structure-observations/1',source_sha256='fixture',
                          zero_occupancy_atoms=[],unknown_occupancy_atoms=[])
        request=[dict(chain='A',residue_id='1',residue='ALA')]
        original=deepcopy(graph)
        candidate=propose_missing_backbone_oxygen(graph,observations,request)['candidates'][0]
        self.assertEqual(candidate['status'],'candidate')
        self.assertEqual(graph,original)
        self.assertLess(math.dist(candidate['position_angstrom'],model['positions']['A:1:O']),1e-10)
        self.assertEqual(propose_missing_backbone_oxygen(graph,observations,
                         [dict(chain='A',residue_id='2',residue='GLY')])['candidates'][0]['status'],'unresolved')
        next_n=next(a for a in graph['nodes'] if a['id']=='A:2:N')
        observations['zero_occupancy_atoms']=[next_n]
        self.assertEqual(propose_missing_backbone_oxygen(graph,observations,request)['candidates'][0]['reason'],'unresolved-anchor')


    def test_protein_backbone_cli_matches_api(self):
        import json
        import subprocess
        import sys
        from pathlib import Path
        from seqlib.ideal_protein import ideal_protein_backbone
        root=Path(__file__).resolve().parents[1]
        run=subprocess.run([sys.executable,'-S',str(root/'ssis.py'),'protein-backbone','AGP'],
                           cwd=root,capture_output=True,text=True,check=True,timeout=20)
        self.assertEqual(json.loads(run.stdout),ideal_protein_backbone('AGP'))


    def test_ccd_bank_cached_all_twenty_and_sidechain_report(self):
        # Synthetic geometry for transport and topology only, never a
        # substitute for the live CCD reference conformations.
        from seqlib.protein_templates import (residue_topology, acquire_template_bank,
                                             ideal_protein_heavy)
        from seqlib.ideal_protein import ideal_protein_backbone
        from seqlib.protein.residues import CANONICAL, RESIDUES
        from cacherecycle import BinaryCache
        from tempfile import TemporaryDirectory
        from copy import deepcopy
        import math
        sequence='ACDEFGHIKLMNPQRSTVWY'
        by_residue={RESIDUES[c].name3.upper():c for c in CANONICAL}
        sources={}
        for code in sequence:
            residue=RESIDUES[code].name3.upper()
            names,bonds=residue_topology(code)
            backbone=ideal_protein_backbone(code)
            pos={name:backbone['positions']['A:1:'+name] for name in ('N','CA','C','O')}
            side=sorted(names-set(pos))
            for i,name in enumerate(side):
                theta=math.tau*i/len(side)
                pos[name]=[pos['CA'][0],1.4*math.cos(theta),1.4*math.sin(theta)]
            fields=['comp_id','atom_id','type_symbol','pdbx_stereo_config']+[
                'pdbx_model_Cartn_'+axis+'_ideal' for axis in 'xyz']
            lines=['data_'+residue,'loop_']+['_chem_comp_atom.'+f for f in fields]
            for name in sorted(names):
                lines.append(' '.join([residue,name,name[0],'N',*(str(v) for v in pos[name])]))
            lines+=['#','loop_']+['_chem_comp_bond.'+f for f in
                       ('comp_id','atom_id_1','atom_id_2','value_order','pdbx_aromatic_flag')]
            lines += [' '.join([residue,a,b,'DOUB' if {a,b}=={'C','O'} else 'SING',
                                'Y' if code=='W' and {a,b}=={'CE2','CZ2'} else 'N'])
                      for a,b in sorted(bonds)]
            sources[residue]=('\n'.join(lines)+'\n#\n').encode()
        requests=[]
        def transport(url,**kwargs):
            residue=url.rsplit('/',1)[1].removesuffix('.cif')
            requests.append(residue)
            return sources[residue]
        with TemporaryDirectory() as root:
            cache=BinaryCache(root)
            bank=acquire_template_bank(cache=cache,transport=transport)
            self.assertCountEqual(requests,by_residue)
            self.assertEqual(bank,acquire_template_bank(cache=cache,offline=True))
            self.assertEqual(len(requests),20)
            with TemporaryDirectory() as empty:
                with self.assertRaisesRegex(ValueError,'offline CCD cache miss'):
                    acquire_template_bank(cache=BinaryCache(empty),offline=True)
        original=ideal_protein_backbone(sequence)
        model,figure,table,page,preview=build_protein_report(
            sequence,ccd_bank=bank,preview_options=dict(step=.01,max_error=.01))
        self.assertEqual(model['schema'],'ideal-protein-heavy/1')
        self.assertEqual(model['nodes'][:len(original['nodes'])],original['nodes'])
        self.assertEqual({i:model['positions'][i] for i in original['nodes']},original['positions'])
        self.assertEqual(len(model['nodes']),167)
        self.assertEqual(len(set(model['nodes'])),len(model['nodes']))
        self.assertEqual(len(model['template_bonds']),len(model['template_bond_details']))
        self.assertIn(['A:13:CD','A:13:N'],model['template_bonds'])
        aromatic=[b for b in model['template_bond_details'] if b['aromatic']]
        self.assertEqual(len(aromatic),1)
        self.assertEqual(set(aromatic[0]['atoms']),{'A:19:CE2','A:19:CZ2'})
        self.assertEqual(preview[0]['point_ids'],model['nodes'])
        marks=next(t for t in figure['data'] if t.get('ids'))
        self.assertEqual(marks['ids'],model['nodes'])
        self.assertIn('protein-schematic',page)
        self.assertIn('Modeled side-chain heavy atoms',table)
        self.assertTrue(all(d['anchor_max_error_angstrom']<1e-10 for d in model['placement_diagnostics']))
        tampered=deepcopy(bank)
        tampered['templates']['A']['atoms']['CB']['stereo']='R'
        with self.assertRaisesRegex(ValueError,'digest mismatch'):
            ideal_protein_heavy('A',tampered)
        from pathlib import Path
        from seqlib.ideal_protein import read_protein_fasta
        p53=read_protein_fasta(Path(__file__).with_name('p53-canonical.fasta'))
        built=ideal_protein_heavy(p53,bank)
        self.assertEqual(len(built['nodes']),sum(len(residue_topology(c)[0]) for c in p53))
        self.assertEqual(len(built['sequence']),393)
        self.assertEqual(len(built['ccd_sources']),len(set(p53)))

class StructureBenchmarkTest(unittest.TestCase):
    def test_cold_warm_benchmark_with_real_providers(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        from seqlib.acquisition import Client
        from structure_benchmark import benchmark, verify_saved_structure
        from seqlib import load_vendored
        run_cases = load_vendored('ssis_xprobe', 'vendor/xprobe.py').run_cases
        import json

        # Deterministic synthetic input, not a substitute for a live 3KMD run.
        data = ('\n'.join([pdb_line(1,'CA','ALA','A',1,.123,-0.),
                           pdb_line(2,'CA','GLY','A',2,3.923,0.),
                           pdb_line(3,"C4'",'DA','E',1,0.,5.),
                           pdb_line(4,"C4'",'DT','E',2,6.,5.)])+'\n').encode()
        calls = []

        def transport(url, **kwargs):
            calls.append(url)
            return data

        def client(**kwargs):
            kwargs.setdefault('transport', transport)
            return Client(**kwargs)

        with TemporaryDirectory() as root, patch('seqlib.acquisition.Client', side_effect=client):
            out = Path(root)/'benchmark'
            result = benchmark('0SYN',out,format='pdb')
            self.assertEqual(calls, ['https://files.rcsb.org/download/0SYN.pdb'])
            self.assertEqual(result['source_sha256'],hashlib.sha256(data).hexdigest())
            self.assertEqual(result['parsed_atoms'],4)
            self.assertEqual(result['preview_atoms'],4)
            self.assertEqual(result['sizes_bytes']['source_utf8'],len(data))
            self.assertEqual(result['sizes_bytes']['parsed_xyz_binary64'],96)
            self.assertEqual(result['exact_max_error_angstrom'],0.)
            self.assertEqual(result['exact_rms_error_angstrom'],0.)
            self.assertGreater(result['preview_max_error_angstrom'],0.)
            self.assertLessEqual(result['preview_max_error_angstrom'],.01)
            self.assertLessEqual(result['preview_rms_error_angstrom'],
                                 result['preview_max_error_angstrom'])
            self.assertTrue(all(t >= 0 for t in result['seconds'].values()))
            self.assertIsNone(result['browser_render_seconds'])
            self.assertEqual(json.loads((out/'benchmark.json').read_text(encoding='utf-8')),result)
            self.assertEqual((out/'preview.tni').stat().st_size,result['sizes_bytes']['tni1_packet'])
            self.assertTrue((out/'structure.html').is_file())
            expected = result['source_sha256']
            before = {p.relative_to(out): p.read_bytes() for p in out.rglob('*') if p.is_file()}
            verified = verify_saved_structure(out, expected_source_sha256=expected)
            self.assertEqual(verified['status'], 'verified')
            self.assertEqual(verified['sizes_bytes'], result['sizes_bytes'])
            self.assertEqual(verified['preview_atoms'], result['preview_atoms'])
            self.assertEqual(verified['preview_max_error_angstrom'], result['preview_max_error_angstrom'])
            self.assertEqual(before, {p.relative_to(out): p.read_bytes()
                                      for p in out.rglob('*') if p.is_file()})

            def probe(name):
                if name == 'source':
                    return verify_saved_structure(out, expected_source_sha256='0'*64)
                if name == 'missing-cache':
                    saved = out/'parsed-backup'
                    (out/'parsed').rename(saved)
                    try:
                        return verify_saved_structure(out, expected_source_sha256=expected)
                    finally:
                        self.assertFalse((out/'parsed').exists())
                        saved.rename(out/'parsed')
                file = out/('preview.json' if name in ('identity', 'point-error') else 'benchmark.json')
                raw = file.read_bytes()
                value = json.loads(raw)
                if name == 'identity':
                    value['point_ids'][0] = value['point_ids'][1]
                elif name == 'point-error':
                    value['error']['point_distances'][0] += 1.
                else:
                    value['sizes_bytes']['preview_ccz_and_manifest'] += 1
                try:
                    file.write_text(json.dumps(value), encoding='utf-8')
                    return verify_saved_structure(out, expected_source_sha256=expected)
                finally:
                    file.write_bytes(raw)

            negative = run_cases(probe, [
                dict(name=name, value=name, raises=ValueError)
                for name in ('source', 'missing-cache', 'identity', 'point-error', 'size')
            ])
            self.assertTrue(negative['passed'], negative)
            self.assertEqual(calls, ['https://files.rcsb.org/download/0SYN.pdb'])
            with self.assertRaises(FileExistsError):
                benchmark('0SYN',out,format='pdb')
            with self.assertRaisesRegex(ValueError,'exceeds requested max error'):
                benchmark('0SYN',Path(root)/'rejected',format='pdb',max_error=0.)
            self.assertFalse((Path(root)/'rejected'/'benchmark.json').exists())

class StructureBrowserContractTest(unittest.TestCase):
    def test_trace_identity_and_coordinates_are_checked(self):
        from copy import deepcopy
        from structure_browser import validate_traces
        trace = dict(type='scatter3d', mode='markers', ids=['a0'],
                     x=[.12], y=[0.], z=[1.])
        validate_traces([trace], [deepcopy(trace)])
        for key, bad in [('ids',['a1']), ('x',[.13]), ('type','scatter')]:
            observed = dict(trace, **{key:bad})
            with self.subTest(key=key), self.assertRaisesRegex(ValueError,key):
                validate_traces([trace], [observed])
        with self.assertRaisesRegex(ValueError,'count'):
            validate_traces([trace], [])

