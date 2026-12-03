# SciSeqInfSuites (SSIS)

**Scientific Sequence Informatics Suites**

🌐 [GitHub Pages](https://myon-bioinformatics.github.io/SciSeqInfSuites/) · 🏠 [Portfolio](https://myon-bioinformatics.github.io/)

<p align="center">
  <img src="https://myon-bioinformatics.github.io/SciSeqInfSuites/icon.png" alt="SciSeqInfSuites icon" width="160" />
</p>

[Icon](https://myon-bioinformatics.github.io/SciSeqInfSuites/icon.png) · [Favicon](https://myon-bioinformatics.github.io/SciSeqInfSuites/favicon.png)
## Summary
![DNA_IMAGE](line_dna_short.webp)

- Narrowly, find sequences including nucleotide (or amino acid) spaces and output the results to CSV files.
- Broadly, you can find the specific sequences of front and back while ignoring the middle sequences.
- Language: Python (CI lanes: 3.10 runtime; 3.11, 3.12, 3.15 development)
>__Note__ Bioinformatics tips are collected on the [repository Wiki](https://github.com/myon-bioinformatics/SciSeqInfSuites/wiki).

![GitHub license](https://img.shields.io/github/license/myon-bioinformatics/SciSeqInfSuites)
![GitHub last commit](https://img.shields.io/github/last-commit/myon-bioinformatics/SciSeqInfSuites)
[![CI](https://github.com/myon-bioinformatics/SciSeqInfSuites/actions/workflows/ci.yml/badge.svg)](https://github.com/myon-bioinformatics/SciSeqInfSuites/actions/workflows/ci.yml)

[![GitHub followers](https://img.shields.io/github/followers/myon-bioinformatics?style=social)](https://github.com/myon-bioinformatics)
[![Reddit User Karma](https://img.shields.io/reddit/user-karma/combined/myon_reddit?style=social)](https://www.reddit.com/user/myon_reddit/)
[![Twitter Follow](https://img.shields.io/twitter/follow/myonitbusiness?style=social)](https://twitter.com/myonitbusiness)



## Concept overview

![Sequence inputs and anchor pairs pass through matching and analysis tools to CSV or JSONL results and hit summaries.](docs/images/repository-concept.png)

Anchor sequences and gap constraints drive matching, with CSV/JSONL output and follow-on sequence summaries. Command-specific formats, supported inputs, and scientific limits are documented below.

### Challenges, roles, and outcomes

![Challenges, roles, and outcomes for sequence reading, anchor-gap matching, candidate analysis, and result summaries.](docs/images/repository-concept-v2.png)

Search multiple mRNAs for a similar or reverse-complementary region with one command.
Both orientations, local alignments, coordinates and short-query seed patterns are included by default.
[Transcript search examples](docs/roadmap-tools.md#transcript-region-search)

Inspect one RNA residue's sequence neighbours, consensus partner and mapped 3D contacts with
[`base-neighbors`](docs/roadmap-tools.md#rna-base-neighbours). Export an entire deposited model for [3D inspection and classification](docs/roadmap-tools.md#inspect-deposited-3d-coordinates).

To align unaligned DNA/RNA records, run `python -S ssis.py align transcripts.fa > aligned.sto`.
Use `--format fasta` for aligned FASTA. [Algorithm and Rfam accuracy results](docs/roadmap-tools.md#generate-an-alignment-from-unaligned-fasta).

To search an annotated Stockholm alignment, run
`python -S ssis.py annotated-match tests/fixtures/tRNA5.sto --left GUUC --right GA`.
Each hit includes its ungapped positions, alignment columns and consensus annotation.

To map a search hit or annotation onto an aligned second record, use the
[`project` CLI or `project_interval` HTTP/MCP tool](docs/roadmap-tools.md#project-a-search-hit-or-annotation-across-an-alignment).

Complementary view of sequence readers, matching/candidate tools, and result summaries. Formats and limits vary by command; the comparison tools use already-aligned sequences and do not perform alignment or infer homology.

## Layout

- Root: `ssis.py` is the sole supported CLI entry point, including MCP (`python -S ssis.py service stdio`) and HTTP (`python -S ssis.py service http`). The obsolete batch launcher has been removed. Its historical inputs/outputs remain in `legacy/`; use `ssis.py match` for current sequence searches.
- `seqlib/`: the helper modules (`sequence_readers.py`, `sequence_service.py`, matchers, comparison, summaries, and `seqlib/protein/`). Import them as `from seqlib.sequence_readers import ...`, `from seqlib.sequence_service import ...`, and `from seqlib.protein.features import ...`.
- `tests/`, `docs/`, `scripts/`, `examples/` and `vendor/` hold the rest.

### Migrating helper imports

The helper-module move is an intentional Python import-path change. Replace
`from sequence_readers import read_sequences` with
`from seqlib.sequence_readers import read_sequences`, replace
`import anchor_matcher` with `from seqlib import anchor_matcher`, and update
`sequence_service` and `protein` imports to `seqlib.sequence_service` and
`seqlib.protein.*`. Apply the same `seqlib.` prefix to other helper imports and
string-based mock/patch targets. There are no root-level compatibility aliases;
`ssis.py` remains at the repository root. Copy the `seqlib/` directory alongside
`ssis.py` when distributing the source runtime.

Previously pickled helper objects refer to the old module names and will not
load unchanged. Before upgrading, export trusted stored objects to an explicit
interchange format such as JSON and reconstruct them with the new API. New
pickles refer to `seqlib` and cannot be loaded by older checkouts. Only load
pickle data from trusted sources.

## Search, summarize and analyze

Runtime remains standard-library only. [Roadmap tools and contracts](docs/roadmap-tools.md)
cover the new CLI, limits, coordinate semantics and optional adapters.

```sh
python -S ssis.py match input.fa --left AC --right GT --min-gap 1 --jsonl
python -S ssis.py candidates input.fa --mode pairwise --seed 42 --limit 1000
python -S ssis.py summarize-hits hits.csv --gap-merge 10000 --top 10
python -S ssis.py compare a.fa b.fa --alphabet dna --window 21 --summary
python -S ssis.py nucleotide-features input.fa --alphabet dna --jsonl
python -S ssis.py translate input.fa --frame 0 --strand + --jsonl
python -S ssis.py rna-fold input.fa --jsonl
```

To inspect the strongest hit counts first, add `--top 10` to `match` and omit
`--jsonl`. Each result links back to its record, pattern and first match span.
[Optional Jev review and ranking rules](docs/roadmap-tools.md#search-priority).

Also available: JSON pattern packs; JSON/JSONL and GenBank ORIGIN readers;
FASTA/FASTQ/text chunk search; poly-A/TSD/SNP/STR clues; pH charge/pI;
preprocessing with receipts and MEGA export; NCBI acquisition; PDB/mmCIF
geometry; bounded HTTP/MCP adapters and an optional Jev routing boundary.
External services, scientific model quality and Docker deployment need their
own operational validation. FASTA↔TSV conversion remains out of scope.

## Scientific waveform sampling

`seqlib.wave.sample_wave(components, sample_rate_hz=..., samples=..., offset=0)` generates a bounded numerical sinusoidal superposition. Each component declares `frequency_hz`, `amplitude`, and optional `phase_rad`. Samples start at time zero and use `t = n / sample_rate_hz`; frequencies must be nonnegative and strictly below Nyquist. No plotting, audio playback, animation, or physical propagation model is implied.

```sh
python -S ssis.py wave --sample-rate 100 --samples 100 --component 3 0.5 0 --component 7 1.5 0.2 --offset 0.3
```

The JSON `ssis-wave/1` contains explicit time coordinates, amplitudes, input components and sampling parameters. Limits: 32 components, 100,000 samples and 1,000,000 component evaluations. Floating-point results are deterministic for the same runtime; use tolerance-based numerical comparisons across runtimes.

## Protein sequence tools (in development)
Standard library only. Development CI uses Python 3.11, 3.12 and 3.15. Values are sequence-derived hints, not structure.

```sh
python ssis.py fasta validate in.fasta
python ssis.py protein features in.fasta            # JSON (protein-hints/1)
python ssis.py protein profile in.fasta --window 9  # per-residue TSV (or --json / --jsonl)
python ssis.py protein roi in.fasta --ascii         # regions of interest (heuristic)
```

Ambiguity codes B/Z/J/X are excluded by default (`--ambiguity mean-of-candidates` to opt in). Exit code 2 means an input error. Details, thresholds and limitations: [docs/protein.md](docs/protein.md).

## 🧬 可逆な塩基・タンパク質ビット詰め（SQS1）

DNA・RNAを2ビット/残基、標準20アミノ酸を5ビット/残基に
**厳密に往復できる形式**で格納する `seqlib/sequence_bitpack.py` を追加しました。
長さ、配列種別、CRC32、終端パディングを検査し、曖昧記号や欠損を
勝手に補完しません。得られたバイト列はCCCC #37の互換性を保った`spell/unspell`に渡せます。

このビット詰めが**配列の情報量削減**を担当し、CCCCは文字表現を担当し、PSWBはページ保存UIを担当します。
[仕様・上限・PSWBとの接続例](docs/sequence-bitpack.md)。

## Experimental vacuum 3D mechanics

The stdlib-only `vacuum` CLI evaluates Coulomb, Lennard-Jones,
harmonic-bond, angle, proper-torsion and improper energies and analytic
atomic forces from a **known** PDB/mmCIF structure
and explicit atom-level force-field parameters. It returns display-ready
3D coordinates for DRAgoWing. This is a small, deterministic single-point
baseline, **not** sequence-to-fold prediction, energy minimization or
a validated molecular-dynamics engine. See [the contract, examples and
limitations](docs/vacuum-3d.md).

```sh
python -S ssis.py vacuum molecule.pdb --input-format pdb --parameters forcefield.json
```

The isolated-pair reference also supports a calculation-free-of-sampling
analytic energy envelope over an explicitly supplied distance interval:

```sh
python -S ssis.py pair-reference --parameters isolated-pair.json --energy-range-nm 0.3 0.8
```

The Coulomb and Lennard-Jones extrema bound the total energy; the two
component extrema need not occur at the same distance. Bounds are ordinary
floating-point calculations, not certified outward-rounded intervals or a
molecular optimizer.

## Streaming sequence readers

`sequence_readers.read_sequences()` yields common `SequenceRecord` values from
FASTA, FASTQ, plain text, CSV, TSV, JSON, JSONL and the GenBank ORIGIN subset, including
gzip/bz2/xz/lzma paths (CSV/TSV need an explicit sequence column). Runtime is
stdlib-only. Contract, detection rules, supported subset and migration map:
[docs/sequence-readers.md](docs/sequence-readers.md).

## Aligned sequence comparison

The stdlib-only comparison tools accept already-aligned DNA, RNA, or protein
pairs. They do not perform alignment or infer homology.

```sh
python -S ssis.py compare a.fasta b.fasta --alphabet dna
python -S ssis.py compare a.fasta b.fasta --alphabet dna --window 21 --step 5
python -S ssis.py compare a.fasta b.fasta --alphabet protein --ascii --width 60
```

S1 reports exact identity and comparison coverage. S2 adds sliding-window
identity/local divergence and an ASCII aligned diff while preserving the same
gap and ambiguity policies. Details and scientific boundaries:
[docs/comparison.md](docs/comparison.md).

## SEARCH_SEQUENCE_IMAGE
![SciSeqInfSuites search illustration](docs/images/search_seq_including_spaces-search.jpg)

## References
- About Nucleotides:https://www.ncbi.nlm.nih.gov/nuccore/
- About amino-acid: https://www.ncbi.nlm.nih.gov/protein/


## Test evidence

The stdlib [anchor/gap matcher](docs/anchor-matcher.md) supports exact/ranged
gaps, coordinate-preserving normalization, IUPAC DNA compatibility and reverse
search as a separate importable module.

pytest is a development dependency with a lower bound only (`pytest>=9.1.1`).
CI runs that suite with `uv run --locked pytest`, and preserves native pytest
JSONL and JUnit while retaining the `python -S` runtime isolation lane. See
[recording and exploration](docs/pytest-observations.md).

## Runtime and development Python policy

The standard-library runtime supports Python 3.10+ (✅ 3.12 confirmed by SHA comparison / 🧪 built and tested on the newest 3.x / ⭐ recommended: the newest 3.x); this change preserves the
existing runtime floor. The shared stdlib runtime job in `ci.yml` checks Python 3.10
with `python -S`, without installing pytest or any third-party package.
Development/test environments use Python 3.11+ and a committed uv lock:

```sh
uv sync --locked --python 3.11
uv run --locked pytest
python -S -m unittest discover -s tests -p test_sequence_readers.py -v
```

`pyproject.toml` is the canonical development dependency definition. pytest is
declared there as a lower bound only.
The runtime has no third-party dependencies. Runtime metadata does not
raise the source/vendoring floor to the development floor. CI pins setup-uv
v10.3.3 by full commit SHA and selects uv version latest. Every other action,
including those from the actions organization, is also pinned to a full commit
SHA with its release tag as a comment. Setup actions
using Node 24 require runner 2.327.1 or newer (GitHub-hosted runners are used).

CI checks the stdlib runtime floor on Linux, Windows and macOS. One test matrix
owns all locked pytest environments, including Windows and macOS at Python 3.15.
Each producer preserves native observations and its exact JUnit report for the
unified identity collector.
Intermediate Python 3.13/3.14 lanes are not independently scheduled.

## Discover production entry points

```sh
python -S ssis.py discover ./data --format fasta --format fastq --pattern 'sample*'
```

The native command lists sequence input candidates using the existing reader format/compression rules. [Discovery usage and optional source inspection](docs/convention-discovery.md).

## Focused test discovery

See [standard-library discovery commands](docs/unittest-discovery.md) for
validated `python -S -m unittest discover` recipes, filename/name filtering,
and the boundary with the full pytest suite.


### Sampled-signal processing

`seqlib.signal` owns channel-by-frame PCM WAV I/O, peak/RMS and dBFS,
FFT/STFT, dominant frequency, RBJ low/high/band-pass filters, and silence
intervals. These implementations and regression suites originate from
[SakAnalytics @ a7ed28d5b632](https://github.com/myon-bioinformatics/SakAnalytics/blob/a7ed28d5b632de62377c6b9a951ca1c80b79bcf1/sakanalytics.py).
The existing `seqlib.wave.sample_wave` generates sinusoidal superpositions;
pass `[record["values"]]` to signal processing functions. Audio playback,
composition, and visualization remain consumer responsibilities.

CLI: `python -S -m seqlib.signal wav-info tone.wav` (also `levels`,
`spectrum [--stft]`, `silence`). JSON never emits nonfinite values.
