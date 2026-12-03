# Native pytest evidence

CI writes `reports/pytest-events.jsonl` through the shared xprobe pytest adapter
and preserves it with the JUnit report, including when tests fail. All Python matrix jobs use the adapter. The application runtime remains stdlib-only.

For local runs, choose a fresh destination (existing evidence is never overwritten):

```sh
uv run --locked pytest -p vendor.xprobe_pytest --xprobe-jsonl=reports/local-001.jsonl --xprobe-repository=myon-bioinformatics/SciSeqInfSuites
```

The vendored adapter is byte-for-byte from xprobe commit
`326acd667e13b21bf53ccc1590af960edf8cbf6c`, `scripts/xprobe_pytest.py`.
Its license lives in `vendor/`; commit/blob/SHA-256 identity for all shared
vendor files is recorded in `vendor.lock.json`. Update from a reviewed upstream
commit and refresh the lock together.

Records distinguish setup/call/teardown and collection, with native failure,
error, skip, xfail, xpass and strict XPASS outcomes. Records describe phases,
not one final result per test. A finish record's `complete` means no observations
were dropped; it does not mean tests passed. Missing finish means partial evidence.
The pytest exit status is preserved. Serial pytest only; xdist is not supported.

Repository identity is explicit. Hosted CI uses the current `github.repository`
identity; local runs use `myon-bioinformatics/SciSeqInfSuites`. Existing reports
retain their original repository identity and are not rewritten. Commit SHA stays null until supplied from the
canonical metadata producer; GitHub's environment SHA is not substituted.
Tracebacks, captured output, marker reasons and parameter labels are omitted.
Test names remain visible, and node hashes are not encryption. Reports are
14-day Actions artifacts, not published Pages content.

## Explore downloaded reports

Use the pinned local helper; no separate xprobe checkout is required:

```sh
python -S -c "from pathlib import Path; from vendor.xprobe import corpus_from_json, merge_cases; rows = corpus_from_json(Path('reports/local-001.jsonl').read_text(encoding='utf-8'), jsonl=True); print(len(merge_cases(rows)))"
```

`vendor/xprobe.py` is byte-for-byte from merged upstream receipt-helper revision
`642999cea4185a68bffa7f7ccc46bd78dde03e5a` ([paired xprobe PR #5](https://github.com/myon-bioinformatics/xprobe/pull/5)), with identity
recorded in `vendor.lock.json` and the shared `vendor/xprobe-LICENSE`.
Use `vendor.xprobe.corpus_from_json(text, jsonl=True)` to validate observations,
`merge_cases(*corpora)` to deduplicate identical IDs (conflicts raise), and
`corpus_to_json(rows, jsonl=True)` to serialize them. Preserve run IDs when merging;
do not deduplicate distinct executions merely because test names match.
Upstream owns helper unit tests; this repository checks provenance and consumer
integration. Use `vendor.xprobe.pytest_receipt(raw_jsonl, expected_context=...)`
before corpus deduplication to validate one complete run. The shared helper owns
start/schema/finish, ID continuity, identity and phase/count validation. A valid
receipt does not make a failed run pass: compare its preserved exit status with
the producer process. Missing finish, dropped observations, mixed runs and
malformed/count-inconsistent evidence raise ValueError.

The vendor update and removal of local envelope/identity checks are part of this
same SearchSeq PR #24. The upstream receipt tests and adapter integration own
xfail/XPASS/setup/teardown and corrupt-evidence coverage; the local nested smoke
test runs a real reader assertion failure and checks the adapter/helper connection.
FASTA/FASTQ domain regressions remain here. xprobe PR #5 was merged first;
this pin references its squash merge commit. Before merging SearchSeq #24,
verify CI and workflow validation on the consumer's repinned current head.
Future upstream revisions must refresh this pin and `vendor.lock.json` checks.
Keep downloaded artifacts in separate job directories so identical filenames
do not overwrite each other. Run IDs distinguish observations across jobs.

Reproduction inputs and chat-text references must be explicit, reviewed records
linked by `origin_id`; this adapter does not infer causes or ingest chat history.

## CI gates and shared coverage

CodeQL is deliberately removed from this repository's CI. The behavior gates
are `python -S -m unittest discover -s tests` plus the locked `uv run --locked pytest` suite on
Python 3.11, 3.12 and 3.15; Windows/macOS use Python 3.15 for both the stdlib smoke
and locked pytest. Python 3.10 retains the shared stdlib-only reader smoke.
A failed test retains its nonzero status. Workflow changes are
checked by the `actionlint` job in CI (the parent's shared reusable workflow).
Docs-only changes do not trigger the CI workflow.

| Coverage / evidence | Source and role |
| --- | --- |
| Reader behavior | `tests/test_sequence_readers.py`: FASTA/FASTQ, malformed input, compression, stream ownership, record-boundary blanks, provenance and 8192-character sniff boundaries |
| Existing domain regression | Anchor matcher, protein parser/features/rendering, CLI golden outputs and comparison tests in `tests/` |
| Cross-repository adapter integrity | `tests/test_fleet.py` (`fleet_check.check_lock` with `commits=` / `sources=`, `test_pinned_runtime_helper`): lock entries and vendored xprobe helper/adapter bytes |
| Shared receipt validation | xprobe `tests/test_pytest_receipt.py` and `tests/test_pytest_adapter.py`: generic receipt corruption, all native outcomes, truncation/interruption and producer integration |
| Reader evidence integration | `test_native_failure_evidence`: runs a real reader assertion failure through the vendored adapter, calls the shared receipt validator, checks preserved exit status and omitted private diagnostics |
| Shared JUnit identity | `myon-bioinformatics/myon-bioinformatics/.github/workflows/reusable-junit-identity.yml@main`: collects the exact reports for the current event (one Linux report on PRs; three Linux and two portability reports on main/schedule), runs even after producer failure and preserves collection evidence |

The shared collector checks report identity/completeness; pytest checks behavior.
Neither a successfully collected report nor a complete native finish receipt
turns a failed test into a pass. These checks do not claim CodeQL-equivalent
static security analysis. Reuse upstream helpers with provenance and meaningful
consumer regressions, rather than copying unrelated repositories' full suites.
