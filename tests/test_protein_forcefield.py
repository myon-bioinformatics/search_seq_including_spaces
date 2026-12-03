"""Synthetic parameter tables; analytic regression, not a biochemical force field."""
import copy
import math
import unittest
from seqlib.protein_forcefield import compile_protein_forcefield, evaluate_parameterized_protein
from seqlib.vacuum_model import K_COULOMB


def fixture():
    names=['N','CA','C','O']
    ids=['A:1:'+name for name in names]
    xyz=[[0.,0.,0.],[1.46,0.,0.],[2.,1.4,0.],[2.,2.,1.]]
    model=dict(schema='ideal-protein-backbone/1',unit='angstrom',
               coordinate_status='idealized',nodes=ids,
               atoms=[dict(id=i,chain='A',residue_id='1',residue='ALA',name=name,
                           element=name[0],coordinate_status='idealized')
                      for i,name in zip(ids,names)],
               positions=dict(zip(ids,xyz)),template_bonds=[ids[i:i+2] for i in range(3)])
    types={name:dict(element=name[0],sigma_nm=.3,epsilon_kj_mol=0.) for name in names}
    sites={name:dict(type=name,charge_e={'N':.5,'O':-.5}.get(name,0.)) for name in names}
    library=dict(schema='protein-forcefield-library/1',scope=model['schema'],
                 source='synthetic analytic test',source_sha256='0'*64,
                 atom_types=types,variants={'ALA-demo':dict(residue='ALA',atoms=sites)},
                 bonds=[dict(types=names[i:i+2],r0_nm=.15,k_kj_mol_nm2=0.) for i in range(3)],
                 angles=[dict(types=names[i:i+3],theta0_deg=110.,k_kj_mol_rad2=0.) for i in range(2)],
                 torsions=[dict(types=names,terms=[])],scale14=dict(coulomb=.5,lj=.5))
    selection=dict(schema='protein-forcefield-selection/1',variants={'A:1':'ALA-demo'},impropers=[])
    return model,library,selection


class ProteinForcefieldTests(unittest.TestCase):
    def test_exact_assignment_and_existing_kernel(self):
        model,library,selection=fixture()
        originals=copy.deepcopy((model,library,selection))
        report=compile_protein_forcefield(model,library,selection)
        self.assertTrue(report['coverage_complete'])
        self.assertEqual(report['missing'],[])
        self.assertEqual(report['expected_bonds'],3)
        self.assertEqual(report['expected_angles'],2)
        self.assertEqual(report['expected_proper_paths'],1)
        self.assertEqual(report['parameters']['pair_scales'],[dict(atoms=[0,3],coulomb=.5,lj=.5)])
        self.assertEqual([s['atom_id'] for s in report['parameters']['sites']],model['nodes'])
        self.assertEqual(report['total_charge_e'],0.)
        actual=evaluate_parameterized_protein(model,library,selection)['evaluation']
        r=math.dist(model['positions'][model['nodes'][0]],model['positions'][model['nodes'][-1]])/10
        self.assertAlmostEqual(actual['energy_kj_mol']['total'],K_COULOMB*.5*.5*(-.5)/r)
        self.assertEqual(actual['atom_ids'],model['nodes'])
        self.assertEqual((model,library,selection),originals)

    def test_missing_terms_never_generate_partial_parameters(self):
        for kind in ('bonds','angles','torsions'):
            model,library,selection=fixture()
            library[kind].pop()
            report=compile_protein_forcefield(model,library,selection)
            self.assertFalse(report['coverage_complete'])
            self.assertTrue(any(m['kind']==kind for m in report['missing']))
            self.assertIsNone(report['parameters'])
            with self.assertRaisesRegex(ValueError,'incomplete'):
                evaluate_parameterized_protein(model,library,selection)
        model,library,selection=fixture()
        library['variants']['ALA-demo']['atoms'].pop('O')
        report=compile_protein_forcefield(model,library,selection)
        self.assertEqual(report['assigned_atom_count'],3)
        self.assertFalse(report['coverage_complete'])
        self.assertIsNone(report['parameters'])

    def test_explicit_scope_and_ambiguity_guards(self):
        for change in ('scope','variant','scale','duplicate','element','edge','improper'):
            model,library,selection=fixture()
            if change=='scope': library['scope']='all-atom'
            if change=='variant': selection['variants'].clear()
            if change=='scale': library.pop('scale14')
            if change=='duplicate':
                library['bonds'].append(dict(library['bonds'][0],types=['CA','N']))
            if change=='element': library['atom_types']['N']['element']='C'
            if change=='edge': model['template_bonds'].append(model['template_bonds'][0][::-1])
            if change=='improper':
                selection['impropers']=[dict(atom_ids=model['nodes'],phi0_deg=0.,k_kj_mol_rad2=1.)]
            with self.subTest(change=change),self.assertRaises(ValueError):
                compile_protein_forcefield(model,library,selection)

    def test_ring_shorter_paths_are_not_scaled(self):
        model,library,selection=fixture()
        model['template_bonds'].append([model['nodes'][0],model['nodes'][3]])
        report=compile_protein_forcefield(model,library,selection)
        self.assertEqual(report['scaled_14_pairs'],0)
        self.assertEqual(report['expected_proper_paths'],4)
        self.assertFalse(report['coverage_complete'])
