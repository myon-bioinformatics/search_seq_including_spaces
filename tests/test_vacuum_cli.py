import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def pdb_line(serial, x):
    return (f'ATOM  {serial:5d} {"CA":>4s} {"ALA":3s} A{serial:4d}    '
            f'{x:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{10:6.2f}          {"C":>2s}')


class VacuumCliTests(unittest.TestCase):
    def test_pdb_to_vacuum_json_and_invalid_parameters(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            structure = root / "molecule.pdb"
            structure.write_text(pdb_line(1, 0) + "\n" + pdb_line(2, 10) + "\n", encoding="utf-8")
            parameter_path = root / "forcefield.json"
            fields = {"schema": "vacuum-forcefield/1",
                      "sites": [{"atom_id": str(i), "charge_e": charge,
                                 "sigma_nm": 0.3, "epsilon_kj_mol": 0}
                                for i, charge in ((1, 1), (2, -1))],
                      "bonds": []}
            parameter_path.write_text(json.dumps(fields), encoding="utf-8")
            args = [sys.executable, "-S", str(ROOT/"ssis.py"), "vacuum", str(structure),
                    "--input-format", "pdb", "--parameters", str(parameter_path)]
            result = subprocess.run(args, cwd=ROOT, capture_output=True, text=True, check=False)
            self.assertEqual(result.returncode, 0, result.stderr)
            doc = json.loads(result.stdout)
            self.assertEqual(doc["schema"], "vacuum-evaluation/1")
            self.assertEqual(doc["atom_count"], 2)
            self.assertLess(doc["energy_kj_mol"]["total"], 0)
            self.assertEqual(doc["visualization"]["positions"]["a1"], [10.0, 0.0, 0.0])
            parameter_path.write_text('{"schema":"vacuum-forcefield/1","schema":"duplicate"}', encoding="utf-8")
            failure = subprocess.run(args, cwd=ROOT, capture_output=True, text=True, check=False)
            self.assertEqual(failure.returncode, 2)
            self.assertIn("duplicate JSON key", failure.stderr)


if __name__ == "__main__":
    unittest.main()
