"""Keep the documented source-only container and Python examples runnable."""
import ast
import json
from pathlib import Path
import re
import shutil
import tempfile
import unittest
from unittest.mock import patch

from test_sequence_discovery import run_cli

ROOT = Path(__file__).resolve().parents[1]


class ServiceDistributionTests(unittest.TestCase):
    def test_docker_copy_layout_starts_service_without_site_packages(self):
        # Exercise exactly the Dockerfile's simple COPY source selections, without
        # requiring a daemon or pulling an image during the stdlib test suite.
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory)
            for line in (ROOT / 'examples/service/Dockerfile').read_text().splitlines():
                if not line.startswith('COPY '):
                    continue
                _, source, destination = line.split()
                matches = list(ROOT.glob(source))
                self.assertTrue(matches, source)
                for item in matches:
                    output = target / destination
                    if item.is_dir():
                        shutil.copytree(item, output, dirs_exist_ok=True)
                    else:
                        output.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(item, output / item.name)
            command = next(line[4:] for line in (ROOT / 'examples/service/Dockerfile').read_text().splitlines()
                           if line.startswith('CMD '))
            self.assertEqual(json.loads(command),
                             ["python", "-S", "ssis.py", "service", "http", "--host", "0.0.0.0"])
            run = run_cli(target / "ssis.py", "service", "--help",
                          python_options=("-S",), cwd=target, timeout=20)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertIn("http", run.stdout)
            run = run_cli(target / "ssis.py", "service", "stdio", python_options=("-S",),
                          cwd=target, timeout=20,
                          stdin='{"jsonrpc":"2.0","id":2,"method":"ping"}\n')
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual(json.loads(run.stdout), {"jsonrpc": "2.0", "id": 2, "result": {}})
            self.assertEqual(run.stderr, "")

    def test_helper_package_imports_without_root_aliases(self):
        modules = sorted(path.stem for path in (ROOT / 'seqlib').glob('*.py')
                         if path.stem != '__init__')
        # Keep the existing helper package coverage without freezing the module count.
        self.assertGreaterEqual(len(modules), 22)
        self.assertIn('vacuum_model', modules)
        self.assertIn('sequence_service', modules)
        self.assertEqual({path.name for path in ROOT.glob('*.py')}, {'ssis.py'})
        code = 'import importlib\n' + '\n'.join(
            'importlib.import_module(' + repr('seqlib.' + name) + ')'
            for name in modules)
        run = run_cli("-c", code, python_options=("-S",), cwd=ROOT, timeout=20)
        self.assertEqual(run.returncode, 0, run.stderr)

    def test_documented_library_imports_resolve(self):
        for name in ('anchor-matcher', 'sequence-readers', 'sequence-matcher'):
            document = (ROOT / 'docs' / (name + '.md')).read_text()
            imports = []
            for block in re.findall(r'```python\n(.*?)```', document, re.S):
                tree = ast.parse(block)
                imports.extend(ast.unparse(node) for node in ast.walk(tree)
                               if isinstance(node, (ast.Import, ast.ImportFrom)))
            self.assertTrue(imports, name)
            run = run_cli("-c", "\n".join(imports), python_options=("-S",), cwd=ROOT, timeout=20)
            self.assertEqual(run.returncode, 0, name + ': ' + run.stderr)


    def test_service_is_routed_only_by_public_entry(self):
        import ssis
        from seqlib import sequence_service
        with patch.object(sequence_service, "serve") as serve:
            self.assertEqual(ssis.main(["service", "http", "--host", "127.0.0.1", "--port", "9876"]), 0)
            serve.assert_called_once_with("http", host="127.0.0.1", port=9876)
        with patch.object(sequence_service, "HTTPServer") as server:
            sequence_service.serve("http", host="127.0.0.1", port=9876)
            server.assert_called_once_with(("127.0.0.1", 9876), sequence_service.Handler)
            server.return_value.__enter__.return_value.serve_forever.assert_called_once_with()
        with self.assertRaises(ValueError):
            sequence_service.serve("unknown")
        config = json.loads((ROOT / "examples/service/mcp.json").read_text())["mcpServers"]["sequence-tools"]
        self.assertEqual(config["args"][-2:], ["service", "stdio"])
        self.assertEqual(Path(config["args"][1]).name, "ssis.py")
        self.assertFalse(hasattr(sequence_service, "main"))
        self.assertFalse((ROOT / "legacy" / "definition_main.py").exists())
        invalid = run_cli(ROOT / "ssis.py", "service", "unknown",
                          python_options=("-S",), cwd=ROOT, timeout=20)
        self.assertEqual(invalid.returncode, 2)
        self.assertEqual(invalid.stdout, "")
        # Ordinary commands must not import HTTP/stdio service implementation.
        run = run_cli("-c", "import sys, ssis; ssis._build_parser(); assert 'seqlib.sequence_service' not in sys.modules",
                      python_options=("-S",), cwd=ROOT, timeout=20)
        self.assertEqual(run.returncode, 0, run.stderr)


if __name__ == '__main__':
    unittest.main()
