"""Verify 3KMD CI dispatch uses the locked canonical execution provider."""
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from scripts import ci_checks as checks


SHA = "a" * 40


def result(*, stdout="", returncode=0, timed_out=False):
    return SimpleNamespace(stdout=stdout, returncode=returncode, timed_out=timed_out)


class BrowserDispatchTests(unittest.TestCase):
    def test_sha_mismatch_blocks_browser(self):
        with patch.object(checks._cli, "run_command", return_value=result(stdout="b" * 40)) as run:
            with self.assertRaisesRegex(SystemExit, "SHA mismatch"):
                checks.cmd_run_3kmd_browser(SHA, "reports/3kmd")
        run.assert_called_once()
        command = run.call_args.args[0]
        self.assertEqual(command.argv[:2], ("git", "-C"))
        self.assertEqual(command.argv[-2:], ("rev-parse", "HEAD"))
        self.assertEqual(run.call_args.kwargs["timeout"], 10)
        self.assertTrue(run.call_args.kwargs["check"])
        self.assertEqual(run.call_args.kwargs["max_output_bytes"], 4096)

    def test_browser_dispatch_preserves_argv_env_and_status(self):
        with tempfile.TemporaryDirectory(prefix="ssis 日本語 ") as directory:
            root = Path(directory)
            btk = root / ".test-deps" / "BrowserTestKit"
            with patch.object(checks, "ROOT", root), patch.dict(os.environ, {"PYTHONPATH": "old"}):
                with patch.object(checks._cli, "run_command", side_effect=[
                    result(stdout=SHA + "\n"), result(returncode=7),
                ]) as run:
                    self.assertEqual(checks.cmd_run_3kmd_browser(SHA, "reports/with space"), 7)
            self.assertEqual(run.call_count, 2)
            call = run.call_args_list[1]
            self.assertEqual(call.args[0].argv, (
                "uv", "run", "--project", str(btk), "--locked", "--no-dev",
                "--group", "browser", "--python", sys.executable,
                "python", "examples/structure_browser.py", "reports/with space",
            ))
            self.assertEqual(call.kwargs["cwd"], root)
            self.assertEqual(call.kwargs["env"]["PYTHONPATH"], os.pathsep.join([
                str(root), str(root / ".test-deps/structure/PySaiyanWeBoo"), str(btk / "tools"),
            ]))
            self.assertFalse(call.kwargs["capture"])
            self.assertEqual(call.kwargs["timeout"], 210)

    def test_timeout_and_incomplete_exit_are_nonzero(self):
        for candidate, expected in (
            (result(returncode=None, timed_out=True), 124),
            (result(returncode=None), 1),
            (result(returncode=0), 0),
        ):
            with self.subTest(candidate=candidate), patch.object(checks._cli, "run_command", side_effect=[
                result(stdout=SHA), candidate,
            ]):
                self.assertEqual(checks.cmd_run_3kmd_browser(SHA, "out"), expected)


if __name__ == "__main__":
    unittest.main()
