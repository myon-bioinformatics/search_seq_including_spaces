"""Downstream integration of the pinned shared pytest adapter."""
import sys
import os, subprocess
from pathlib import Path


from seqlib import load_vendored


pytest_receipt = load_vendored("search_seq_including_spaces_xprobe", "vendor/xprobe.py").pytest_receipt

ROOT = Path(__file__).resolve().parents[1]


def test_native_failure_evidence(tmp_path):
    suite = tmp_path / 'test_sample.py'
    # Keep only the reader -> pytest -> shared-validator integration here.
    # Generic xfail/XPASS/setup/teardown and corrupt receipts are upstream tests.
    suite.write_text('''import io
from seqlib.sequence_readers import read_sequences
def test_failure():
    record, = read_sequences(io.StringIO(">fixture\\nAC\\n"), format="fasta")
    assert record.sequence == "AG", "private diagnostic"
''', encoding='utf-8')
    destination = tmp_path / 'events.jsonl'
    env = dict(os.environ, PYTHONPATH=str(ROOT), PYTEST_DISABLE_PLUGIN_AUTOLOAD='1')
    env.pop('PYTEST_ADDOPTS', None)
    (tmp_path / "conftest.py").write_text(
        "from seqlib import load_vendored\n"
        'load_vendored("search_seq_including_spaces_xprobe_pytest", "vendor/xprobe_pytest.py")\n'
        'pytest_plugins = ["search_seq_including_spaces_xprobe_pytest"]\n',
        encoding="utf-8")
    result = subprocess.run(
        ['uv', 'run', '--locked', '--project', str(ROOT), 'pytest', '-c', os.devnull,
         '--xprobe-jsonl=' + str(destination), '--xprobe-repository=myon-bioinformatics/SciSeqInfSuites',
         '--xprobe-run-id=reader-integration',
         str(suite)], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=60)
    assert result.returncode == 1, result.stdout + result.stderr
    text = destination.read_text(encoding='utf-8')
    receipt = pytest_receipt(text, expected_context={
        'repository': 'myon-bioinformatics/SciSeqInfSuites',
        'commit_sha': None, 'report_id': 'reader-integration'})
    # A receipt must not be attributed to the repository's former name.
    import pytest
    with pytest.raises(ValueError):
        pytest_receipt(text, expected_context={
            'repository': 'myon-bioinformatics/search_seq_including_spaces',
            'commit_sha': None, 'report_id': 'reader-integration'})
    assert receipt['exitstatus'] == result.returncode
    assert receipt['phase_counts']['call'] == {'failed': 1}
    assert 'private' not in text


def test_ci_uses_current_repository_identity():
    workflow = (ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
    assert '--xprobe-repository="${{ github.repository }}"' in workflow
    assert "--xprobe-repository=myon-bioinformatics/search_seq_including_spaces" not in workflow
