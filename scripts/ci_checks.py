"""Declarative CI entry points for SciSeqInfSuites workflows.

Each subcommand replaces an inline multi-line shell step so workflows only call
one canonical command (NagoyAction ``rfp_workflow_check``).

* ``search-review``    -- fetch verified judge weights via TalkCompress and run the
  local search-review CPU comparison (``search-review.yml``).
* ``service-contract`` -- verify the composed service's published port and HTTP
  contract, including the cross-origin rejection (``service-container.yml``).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from seqlib import load_vendored

_cli = load_vendored("ssis_cli_args", "vendor/cli_args.py")


def cmd_search_review(talkcompress: Path, model_dir: Path, results: Path) -> int:
    results.mkdir(parents=True, exist_ok=True)
    for argv in (
        [sys.executable, str(talkcompress / "scripts/ai_readability.py"), "fetch",
         "minilm-l6-xnli-onnx", "--dest", str(model_dir)],
        ["uv", "sync", "--project", str(talkcompress), "--locked", "--only-group", "judge"],
    ):
        print("+", " ".join(argv), flush=True)
        _cli.run_command(_cli.Command(argv), capture=False, check=True)
    ranking = results / "ranking.json"
    with ranking.open("wb") as out:
        # The ranking may be large; preserve direct file streaming and inherited stderr.
        argv = [str(talkcompress / ".venv/bin/python"), str(ROOT / "experiments/search_review/review.py"),
                "--model-dir", str(model_dir), "evaluate"]
        print("+", " ".join(argv), flush=True)
        _cli.run_command(_cli.Command(argv), capture=False, stdout_file=out,
                         cwd=ROOT, check=True, timeout=600)
    shutil.copy(model_dir / "provenance.json", results / "provenance.json")
    r = json.loads(ranking.read_text())
    print(json.dumps({n: {k: v[k] for k in ("metrics", "threshold_counts")}
                      for n, v in (("synthetic", r), ("reference", r["reference"]))}, indent=2))
    return 0


def _post(url: str, payload: bytes, headers: dict[str, str]) -> tuple[int, bytes]:
    request = urllib.request.Request(url, data=payload, method="POST", headers={
        "Content-Type": "application/json", "Accept": "application/json", **headers})
    try:
        with urllib.request.urlopen(request, timeout=5) as response:
            return response.status, response.read()
    except urllib.error.HTTPError as error:
        return error.code, error.read()


def cmd_service_contract(service: str, port: int, response_path: Path) -> int:
    published = _cli.run_command(
        _cli.Command(["docker", "compose", "port", service, str(port)]),
        capture=True, check=True,
    ).stdout.strip()
    if published != f"127.0.0.1:{port}":
        raise SystemExit(f"unexpected published port: {published!r}")
    url = f"http://127.0.0.1:{port}/tools/call"
    payload = json.dumps({"name": "match", "arguments": {"text": "AT", "left": "A", "right": "T"}}).encode()
    status, body = _post(url, payload, {})
    if status != 200:
        raise SystemExit(f"tools/call returned HTTP {status}")
    response_path.write_bytes(body)
    result = json.loads(body)
    assert result["complete"] and [row["span"] for row in result["matches"]] == [[1, 2]], result
    status, _ = _post(url, payload, {"Origin": "https://example.invalid"})
    if status != 403:
        raise SystemExit(f"cross-origin request returned HTTP {status}, expected 403")
    return 0


def cmd_tracked_bytecode() -> int:
    tracked = _cli.run_command_bytes(
        _cli.Command(["git", "ls-files", "-z", "--", "*.pyc", "*.pyo",
                      "__pycache__/*", "*/__pycache__/*"]), cwd=ROOT,
    ).stdout
    if tracked:
        print("::error title=Tracked bytecode::" + repr(tracked), file=sys.stderr)
        return 1
    return 0


def cmd_unittest(log: Path) -> int:
    """Preserve the stdlib suite's exact output, exit status and nonempty test guard."""
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("wb") as output:
        result = _cli.run_command(
            _cli.Command([sys.executable, "-S", "-m", "unittest", "discover", "-s", "tests", "-v"]),
            cwd=ROOT, capture=False, stdout_file=output, merge_stderr=True, timeout=600,
        )
    has_tests = False
    with log.open("rb") as output:
        for line in output:
            sys.stdout.buffer.write(line)
            if re.match(rb"^Ran [1-9][0-9]* tests? in ", line):
                has_tests = True
    if result.timed_out:
        print("::error title=Stdlib suite timeout::Unittest exceeded 600s", file=sys.stderr)
        return 124
    if result.returncode is None:
        print("::error title=Stdlib suite incomplete::No observed exit status", file=sys.stderr)
        return 1
    if result.returncode:
        return result.returncode
    if not has_tests:
        print("::error title=Empty stdlib suite::No tests ran", file=sys.stderr)
        return 1
    return 0


def cmd_run_3kmd_browser(expected_btk_sha: str, out_dir: str) -> int:
    """Verify BrowserTestKit checkout commit and run structure_browser.py."""
    btk = ROOT / ".test-deps" / "BrowserTestKit"
    actual = _cli.run_command(
        _cli.Command(["git", "-C", str(btk), "rev-parse", "HEAD"]),
        cwd=ROOT, timeout=10, max_output_bytes=4096, check=True,
    ).stdout.strip()
    if actual != expected_btk_sha:
        raise SystemExit(f"BrowserTestKit SHA mismatch: expected {expected_btk_sha}, got {actual}")
    env = _cli.build_env({"PYTHONPATH": os.pathsep.join([
        str(ROOT),
        str(ROOT / ".test-deps/structure/PySaiyanWeBoo"),
        str(btk / "tools"),
    ])}, inherit=True)
    res = _cli.run_command(
        _cli.Command([
            "uv", "run", "--project", str(btk), "--locked", "--no-dev",
            "--group", "browser",
            "--python", sys.executable,
            "python", "examples/structure_browser.py", out_dir,
        ]),
        cwd=ROOT, env=env, capture=False, timeout=210,
    )
    if res.timed_out:
        print("::error title=Browser verification timeout::3KMD browser command exceeded 210s", file=sys.stderr)
        return 124
    if res.returncode is None:
        print("::error title=Browser verification incomplete::No observed exit status", file=sys.stderr)
        return 1
    return res.returncode


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    review = sub.add_parser("search-review", help="Fetch verified weights and run the CPU comparison.")
    review.add_argument("--talkcompress", type=Path, default=ROOT / ".talkcompress")
    review.add_argument("--model-dir", type=Path, required=True)
    review.add_argument("--results", type=Path, default=ROOT / "results")
    contract = sub.add_parser("service-contract", help="Verify the composed service port and HTTP contract.")
    contract.add_argument("--service", default="sequence")
    contract.add_argument("--port", type=int, default=8765)
    contract.add_argument("--response", type=Path,
                          default=Path(os.environ.get("RUNNER_TEMP", "/tmp")) / "service-response.json")
    sub.add_parser("tracked-bytecode", help="Reject tracked Python bytecode.")
    suite = sub.add_parser("unittest", help="Run the existing stdlib suite and preserve its output.")
    suite.add_argument("--log", type=Path, required=True)
    kmd = sub.add_parser("run-3kmd-browser", help="Run BrowserTestKit 3D structure browser verification.")
    kmd.add_argument("--expected-btk-sha", required=True)
    kmd.add_argument("--out", default="reports/3kmd-benchmark")
    args = parser.parse_args(argv)
    if args.command == "tracked-bytecode":
        return cmd_tracked_bytecode()
    if args.command == "unittest":
        return cmd_unittest(args.log)
    if args.command == "search-review":
        return cmd_search_review(args.talkcompress, args.model_dir, args.results)
    if args.command == "run-3kmd-browser":
        return cmd_run_3kmd_browser(args.expected_btk_sha, args.out)
    return cmd_service_contract(args.service, args.port, args.response)


if __name__ == "__main__":
    raise SystemExit(main())
