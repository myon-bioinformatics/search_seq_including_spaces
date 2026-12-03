"""Analytic geometry and sequence identity of the PDB-independent guide."""
import json
import math
from pathlib import Path
import subprocess
import sys
import unittest

from seqlib.ideal_dna import ideal_dna_helix


class IdealDNAHelixTests(unittest.TestCase):
    def test_antiparallel_complement_geometry(self):
        seq = 'ACGTA'
        result = ideal_dna_helix(seq)
        self.assertEqual(result['schema'], 'ideal-dna-guide/1')
        self.assertEqual(result['coordinate_status'], 'idealized')
        self.assertEqual(result['sequences_5to3'], {'A':seq,'B':'TACGT'})
        self.assertEqual(len(result['nodes']), 2*len(seq))
        self.assertEqual(len(result['backbone_guides']), 2*(len(seq)-1))
        self.assertEqual(result['base_pair_guides'], [[f'A:{i+1}', f'B:{len(seq)-i}'] for i in range(len(seq))])
        for i, (a,b) in enumerate(result['base_pair_guides']):
            p,q = result['positions'][a], result['positions'][b]
            self.assertAlmostEqual(math.hypot(*p[:2]),10.)
            self.assertAlmostEqual(math.dist(p,q),20.)
            self.assertAlmostEqual(p[2], i*3.4)
            self.assertEqual(p[2],q[2])
            self.assertIn(result['labels'][a]+result['labels'][b], ('AT','TA','GC','CG'))
        p,q = result['positions']['A:1'], result['positions']['A:2']
        self.assertAlmostEqual(math.atan2(q[1],q[0])-math.atan2(p[1],p[0]), math.tau/10.5)
        self.assertGreater(result['positions']['B:1'][2], result['positions']['B:5'][2])

    def test_invalid_and_single_base(self):
        self.assertEqual(ideal_dna_helix('A')['backbone_guides'], [])
        for bad in ('','acgt','AN','AU','A'*10001):
            with self.assertRaises(ValueError):
                ideal_dna_helix(bad)
        for kwargs in ({'radius_angstrom':0}, {'rise_angstrom':float('nan')},
                       {'bases_per_turn':2}, {'radius_angstrom':True}):
            with self.assertRaises(ValueError):
                ideal_dna_helix('AC', **kwargs)

    def test_cli_matches_api(self):
        root = Path(__file__).resolve().parents[1]
        run = subprocess.run([sys.executable,'-S',str(root/'ssis.py'),'dna-helix','ACGT'],
                             cwd=root,capture_output=True,text=True,check=True,timeout=20)
        self.assertEqual(json.loads(run.stdout),ideal_dna_helix('ACGT'))
