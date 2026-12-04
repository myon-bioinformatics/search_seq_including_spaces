"""Exercise actual merged sibling providers in the existing native CI lane."""
import os
from pathlib import Path
import subprocess
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
PROVIDERS={
    'PythDRagoras':'6f8ad57ee273cd01eeda4d7e71f45f11d7964702',
    'DRAgoWing':'5dc3d1c6f3544f9c1c9a797e121a036185c7b026',
    'ascii_artist':'8a949281b74a78c6f8f11d828cf1c2bbac787a94',
    'PySaiyanWeBoo':'73afd827d88a08e9d1fa4913c9de37dfc136be32',
    'TalkCompress':'348b4cc5214d2195e7589a94a8b5cf3f8641f354',
    'CaChereCyCle':'830bb1566b6910edb7debbaf7baffbfd38fc7de9',
}


class StructureProviderIntegrationTests(unittest.TestCase):
    def test_structure_provider_suite(self):
        value=os.environ.get('SSIS_STRUCTURE_PROVIDER_ROOT')
        if not value:
            self.skipTest('explicit pinned structure providers not staged')
        root=Path(value).resolve()
        for name,expected in PROVIDERS.items():
            result=subprocess.run(['git','-C',str(root/name),'rev-parse','HEAD'],
                                  check=True,capture_output=True,text=True,timeout=10)
            self.assertEqual(result.stdout.strip(),expected,name)
        env={**os.environ,'PYTHONPATH':os.pathsep.join(
             [str(ROOT)]+[str(root/name) for name in PROVIDERS])}
        # Use a fresh stdlib-only interpreter and check actual imports, avoiding
        # installed packages, mock renderers or incidental sibling checkouts.
        script=(
            'import importlib, pathlib, sys, unittest; '
            'root=pathlib.Path(sys.argv[1]); '
            'providers=[("pythlib.coordinate_frames","PythDRagoras"),("dragowing","DRAgoWing"),("ascii_artist","ascii_artist"),("pysaiyanweboo","PySaiyanWeBoo"),("talkcompress","TalkCompress"),("cacherecycle","CaChereCyCle")]; '
            'assert all(pathlib.Path(importlib.import_module(m).__file__).resolve()'
            '.is_relative_to(root/r) for m,r in providers); '
            'suite=unittest.defaultTestLoader.discover("examples",pattern="test_structure_report.py"); '
            'assert suite.countTestCases() >= 12; '
            'sys.exit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())'
        )
        run=subprocess.run([sys.executable,'-S','-c',script,str(root)],cwd=ROOT,env=env,
                           capture_output=True,text=True,timeout=120)
        self.assertEqual(run.returncode,0,run.stdout+'\n'+run.stderr)
