"""Fleet contracts through the parent's shared checks (vendor/fleet_check.py): vendor lock and
xprobe provenance, parent pins, action pins, CI Python setup, benchmark guard; stdlib unittest, also under pytest.

Helper behavior tests belong to upstream xprobe; this repository checks provenance and consumer integration.
"""
import json
import re
import sys
from pathlib import Path
import unittest


from seqlib import load_vendored


fleet = load_vendored("search_seq_including_spaces_fleet_check", "vendor/fleet_check.py")

ROOT = fleet.repo_root(__file__)
PARENT_WORKFLOW_PIN = "main"  # 🔁 own sources follow main (2026-11-28)
PARENT_PAGES_PIN = "main"  # 🔁 own sources follow main (2026-11-28)


class FleetTests(unittest.TestCase):
    def test_vendor_lock_matches_checked_in_bytes_accepted_commits_and_sources(self):
        # check_lock verifies ref == commit, the placed bytes against blob_sha / sha256, and each row's origin.
        rows = fleet.check_lock(ROOT, sources={
            "vendor/xprobe.py": ("myon-bioinformatics/xprobe", "xprobe.py"),
            "vendor/xprobe_pytest.py": ("myon-bioinformatics/xprobe", "scripts/xprobe_pytest.py"),
            "vendor/xprobe-LICENSE": ("myon-bioinformatics/xprobe", "LICENSE"),
            "vendor/fleet_check.py": (fleet.PARENT, "fleet_check.py"),
            "vendor/myon-bioinformatics-LICENSE": (fleet.PARENT, "LICENSE"),
            "vendor/cli_args.py": ("myon-bioinformatics/cli_args", "cli_args.py"),
            "vendor/cli_args-LICENSE": ("myon-bioinformatics/cli_args", "LICENSE"),
        })
        self.assertEqual(rows["vendor/xprobe_pytest.py"]["ref"], "main")  # 🔁 bytes are checked by check_lock

    def test_pinned_runtime_helper(self):
        xprobe = load_vendored("search_seq_including_spaces_xprobe", "vendor/xprobe.py")
        self.assertTrue(callable(xprobe.pytest_receipt))

    def test_vendor_loading_uses_the_locked_cli_provider(self):
        provider = load_vendored("ssis_cli_args", "vendor/cli_args.py")
        self.assertIs(provider.load_vendored("search_seq_including_spaces_fleet_check",
                                            ROOT / "vendor/fleet_check.py"), fleet)
        with self.assertRaises(ImportError):
            load_vendored("search_seq_including_spaces_fleet_check", "vendor/xprobe.py")

    def test_parent_workflow_references_use_reviewed_rollout_commit(self):
        pages = fleet.PARENT + "/.github/workflows/reusable-pages-static.yml"
        self.assertIn((pages, PARENT_PAGES_PIN, None), fleet.check_actions(ROOT, workflow="pages.yml"))
        pins = fleet.parent_refs(ROOT)
        pins.remove(PARENT_PAGES_PIN)
        self.assertEqual(set(pins), {PARENT_WORKFLOW_PIN})

    def test_every_action_is_pinned_by_full_sha_with_version_comment(self):
        fleet.check_actions(ROOT)

    def test_setup_precedes_first_plain_python_command(self):
        fleet.workflow_job(ROOT, "test", setup="astral-sh/setup-uv@",
                           inputs=('python-version: "${{ matrix.python-version }}"', "activate-environment: true"))

    def test_benchmark_mismatch_exits_under_optimization_without_reporting_success(self):
        patch = "g['reference'] = lambda *args: types.SimpleNamespace(find_matches=lambda *a, **kw: {})"
        result = fleet.run_main(ROOT, "scripts/benchmark_iupac_masks.py", patch, optimized=True, timeout=30)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("output mismatch", result.stderr)
        self.assertEqual(result.stdout, "")




class UnifiedCIProducerTests(unittest.TestCase):
    def test_legacy_lanes_are_replaced_by_one_matrix(self):
        workflow = (ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
        self.assertFalse((ROOT / ".github/workflows/runtime-compatibility.yml").exists())
        self.assertNotIn("\n  portability:", workflow)
        self.assertNotIn("\n  portability-identity:", workflow)
        self.assertNotIn("PYTHONPATH: build/shared", workflow)
        self.assertNotIn("uv sync --locked", workflow)
        self.assertIn('testpaths = ["tests"]', (ROOT / "pyproject.toml").read_text(encoding="utf-8"))
        runtime = fleet.workflow_job(ROOT, "runtime", "ci.yml")
        self.assertIn("reusable-stdlib-runtime.yml@main", runtime)
        self.assertIn('python-versions: \'["3.10"]\'', runtime)
        self.assertIn('"os":"windows-latest","python":"3.10"', runtime)
        self.assertIn('"os":"macos-latest","python":"3.10"', runtime)
        self.assertNotIn("3.15", runtime)
        job = fleet.workflow_job(ROOT, "test", "ci.yml")
        self.assertIn("runs-on: ${{ matrix.os }}", job)
        self.assertIn("python -S -m unittest discover -s tests -p test_sequence_readers.py -v", job)
        self.assertIn("python -S scripts/ci_checks.py tracked-bytecode", job)
        self.assertIn("python -S scripts/ci_checks.py unittest --log", job)
        self.assertIn("enforce-rfp: true", fleet.workflow_job(ROOT, "actionlint", "ci.yml"))
        self.assertIn("uv run --locked pytest tests -p vendor.xprobe_pytest", job)
        self.assertIn("name: junit-${{ matrix.artifact }}", job)
        self.assertIn("path: reports/${{ matrix.report }}", job)
        self.assertIn("if-no-files-found: error", job)
        self.assertEqual(job.count("if: matrix.os == 'ubuntu-latest' && matrix.python-version == '3.15'"), 6)

    def test_matrix_reports_match_collector_exactly(self):
        job = fleet.workflow_job(ROOT, "test", "ci.yml")
        collector = fleet.workflow_job(ROOT, "failure-identity", "ci.yml")
        matrix_line = next(line for line in job.splitlines() if "include: ${{" in line)
        report_line = next(line for line in collector.splitlines() if "expected-reports:" in line)
        pr, full = map(json.loads, re.findall(r"'(\[.*?\])'", matrix_line))
        pr_reports, full_reports = map(json.loads, re.findall(r"'(\[.*?\])'", report_line))
        self.assertEqual([(row["os"], row["python-version"]) for row in pr],
                         [("ubuntu-latest", "3.15")])
        self.assertCountEqual([(row["os"], row["python-version"]) for row in full],
                              [("ubuntu-latest", "3.11"), ("ubuntu-latest", "3.12"),
                               ("ubuntu-latest", "3.15"), ("windows-latest", "3.15"),
                               ("macos-latest", "3.15")])
        for rows, reports in ((pr, pr_reports), (full, full_reports)):
            self.assertEqual(len({row["artifact"] for row in rows}), len(rows))
            self.assertCountEqual([f'junit-{row["artifact"]}/{row["report"]}' for row in rows], reports)
        self.assertIn('artifact-pattern: "junit-*"', collector)


if __name__ == "__main__":
    unittest.main()


# 🧰 Scripts: 📝 each one describes itself and ⌨️ one that reads sys.argv declares its arguments (argparse /
# cli_args). Read with ast, never run; the portfolio's script catalog reads the same facts.

class ScriptsDescribeThemselves(unittest.TestCase):
    def test_every_script_has_a_description_and_declared_arguments(self):
        fleet.check_scripts(fleet.repo_root(__file__))

    def test_pull_request_ci_stays_quick(self):
        # ⏱ push limited to branches, superseded PR runs cancelled, every job timed (fleet_check.check_ci)
        fleet.check_ci(fleet.repo_root(__file__))

    def test_root_scripts_import_only_the_standard_library(self):
        root = fleet.repo_root(__file__)
        for path in sorted(root.glob("*.py")):
            if path.name != "conftest.py":
                fleet.check_imports(root, path.name)

    def test_no_top_level_vendor_package_imports(self):
        assert fleet.check_no_vendor_package_imports(ROOT) == []


class SharedFailureHandoffTests(unittest.TestCase):
    def test_parity_has_only_the_automatic_ci_entry(self):
        self.assertFalse((ROOT / ".github/workflows/python-result-parity.yml").exists())
        parity = fleet.workflow_job(ROOT, "python-result-parity", "ci.yml")
        self.assertIn("github.event_name == 'pull_request' || github.event_name == 'push'", parity)
        self.assertIn('candidate-versions: "3.12"', parity)
        self.assertIn("compare-python-results@main", parity)

    def test_all_ci_prerequisites_reach_parent_collector(self):
        job = fleet.workflow_job(ROOT, "failure-identity", "ci.yml")
        self.assertIn("needs: [actionlint, vendor-lock, test, python-result-parity, runtime, follow-main]", job)
        self.assertIn("if: ${{ !cancelled() }}", job)
        self.assertIn("producer-failed: ${{ contains(needs.*.result, 'failure') }}", job)
        self.assertIn("reusable-junit-identity.yml@main", job)
        self.assertIn("contents: read", job)
        self.assertIn("actions: read", job)
        self.assertNotIn(": write", job)


    def test_stdlib_runner_preserves_failure_and_rejects_empty_suite(self):
        import tempfile
        from types import SimpleNamespace
        from unittest.mock import patch, MagicMock

        helper = load_vendored("ssis_ci_checks", "scripts/ci_checks.py")
        with tempfile.TemporaryDirectory() as directory:
            log = Path(directory) / "unittest.log"
            for code, output, expected in (
                (0, b"Ran 1 test in 0.001s\nOK\n", 0),
                (0, b"Ran 0 tests in 0.001s\nOK\n", 1),
                (1, b"Ran 1 test in 0.001s\nFAILED\n", 1),
            ):
                with self.subTest(code=code, output=output):
                    with patch.object(helper.subprocess, "run", return_value=SimpleNamespace(returncode=code, stdout=output)) as run:
                        with patch.object(helper.sys, "stdout", MagicMock()):
                            self.assertEqual(helper.cmd_unittest(log), expected)
                    self.assertEqual(log.read_bytes(), output)
                    self.assertEqual(run.call_args.args[0][1:], ["-S", "-m", "unittest", "discover", "-s", "tests", "-v"])


    def test_ci_tracked_bytecode_uses_canonical_binary_runner(self):
        from types import SimpleNamespace
        from unittest.mock import patch
        helper = load_vendored("ssis_ci_checks", "scripts/ci_checks.py")
        provider = load_vendored("ssis_cli_args", "vendor/cli_args.py")
        self.assertIs(helper._cli, provider)
        self.assertFalse(hasattr(helper, "_run"))
        for output, expected in ((b"", 0), (b"bad.pyc\x00", 1)):
            with patch.object(provider, "run_command_bytes",
                              return_value=SimpleNamespace(stdout=output)) as run:
                self.assertEqual(helper.cmd_tracked_bytecode(), expected)
            self.assertEqual(run.call_args.args[0].argv[:4], ("git", "ls-files", "-z", "--"))
