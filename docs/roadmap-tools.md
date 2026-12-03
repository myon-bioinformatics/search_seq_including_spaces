# Sequence roadmap tools

This increment addresses open issues #29 and #30 and implements the executable
baseline across roadmap #2. Runtime remains Python 3.10+ standard library only;
all existing protein golden files and historical batch inputs/outputs are retained; the obsolete batch launcher is removed.

## Delivery map

| Track | Interface | Verification / boundary |
| --- | --- | --- |
| #2 Phase 2 | `match`, `sequence_patterns.load_patterns` | strict versioned pattern packs, CLI JSON/JSONL, reader provenance |
| #2 Phase 3 | `preset`, `sequence_analysis.marker_clues` | explicit poly-A, tandem repeat, SNP allele and repeated-anchor TSD clues |
| #2 Phase 4 / former #4 | extended `read_sequences`, `match --chunk-size` | JSON/JSONL, GenBank ORIGIN subset; bounded overlap FASTA/FASTQ/text search |
| Former #5 | `fetch`, `acquisition.Client` | NCBI search/page/summary/sequence/PubMed; injected offline transports |
| Former #6 | `nucleotide-features`, `nucleotide_pairwise`, `protein-ionization` | composition/entropy/k-mers/codons, transition/transversion, pH charge/pI |
| Former #7 | `rna-fold`, `fold_rna` | bounded Nussinov maximum-pair baseline, deterministic dot-bracket and loop descriptions |
| Former #8 | `preprocess`, `export_records` | filtering, names, deduplication and transform receipts; FASTA/JSONL/MEGA |
| Former #9 | `structure`, `Client.structure` | bounded coordinate subsets, spatial-bin contacts; RCSB acquisition / MMDB lookup link |
| #2 Phases 5–6 | `seqlib/sequence_service.py`, `examples/service` | HTTP/webhook call endpoint, MCP stdio, Docker Compose build and loopback HTTP smoke |
| #2 Phase 7 / former #10 | `sequence_router`, `jev_adapter`, offline orchestration example | deterministic-first routing, official Jev Choice wire contract, explicit thresholds, failure fallback |
| #29 | `summarize-hits`, `compare --window ... --summary` | bounded S3 output with counts, provenance and source-row references |
| #30 | `candidates`, `select_representatives` | pairwise is a **separate fifth mode**; representative selection is an independent opt-in |

Implementation and fixture validation do not constitute deployment or scientific
validation. The [NCBI/RCSB smoke record](https://github.com/myon-bioinformatics/search_seq_including_spaces/issues/2#issuecomment-6157072586)
and the Service container run document bounded operational checks. Live Jev calls and MEGA GUI import are optional interoperability checks.
Search, annotations and alignment take priority. Scientific calibration remains
open for claims about predictive quality.

## Generate an alignment from unaligned FASTA

```sh
python -S ssis.py align transcripts.fa > aligned.sto
python -S ssis.py annotated-match aligned.sto --track coverage --left GUUC --right GA
python -S ssis.py align transcripts.fa --format fasta > aligned.fa
python -S experiments/alignment/evaluate.py --check
```

Supply at least two ungapped, consistently oriented nucleotide sequences with unique FASTA IDs.
The output preserves IDs, input order and ungapped residues (uppercase). Stockholm is the default.
Its `coverage` track uses `*` for a column occupied in every row and `.` for one containing gaps.
This track describes the generated alignment and carries no secondary-structure annotation.

The aligner selects the lower median ungapped length and the lexicographically first ID of that
length as an anchor. It aligns each row to the anchor globally with Needleman–Wunsch. Each
canonical match scores +2 (T and U are equivalent), substitutions and ambiguity symbols score −1,
and every gap residue scores −2. Ties prefer diagonal, then up, then left. Insertions at the same
anchor boundary are left-justified. Two-row output is optimal for these scores. Multiple-row
output is a heuristic and does not use a tree or secondary structure. The total DP budget and
the output size are each limited to eight million cells.

### Rfam reference evaluation

Seven short RNA families from the [Rfam 15.0 seed release](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/Rfam.seed.gz)
supply 2,519 reference rows. Within each family, identical ungapped sequences count once
(the lexicographically first ID represents them). Sorting the representatives by SHA-256 of ID
before partitioning into disjoint groups of 16 makes the evaluation reproducible. The last group
can be shorter, and a lone final row joins the preceding group. All 2,393 retained sequences were
realigned from ungapped input in 153 groups. Reference gap positions and annotations are used
only for scoring. For every pair of rows within a group, the unit of comparison is a pair of
ungapped residue positions occupying the same column, including mismatched bases.
The baseline left-aligns the same ungapped input and pads only the ends.

| Family | Sequence pairs | Generated F1 | Left-justified F1 |
| --- | ---: | ---: | ---: |
| 5S rRNA | 5,283 | 0.604 | 0.436 |
| U1 | 558 | 0.606 | 0.336 |
| U2 | 1,441 | 0.605 | 0.245 |
| tRNA | 7,116 | 0.437 | 0.358 |
| U4 | 1,101 | 0.582 | 0.353 |
| U5 | 1,221 | 0.528 | 0.278 |
| U6 | 1,080 | 0.692 | 0.164 |
| **Pooled** | **17,800** | **0.557** | **0.348** |

Pooled counts are 999,395 recovered reference residue pairs, 754,232 extra pairs and
835,085 missed pairs (precision 0.570, recall 0.545). These metrics describe agreement
with the curated alignments. Related sequences and pairs from the same group share data.
Protein alignment, long mRNAs, structural folding and functional prediction were not evaluated.

The [recorded results](../experiments/alignment/results.json) include each family's counts.
The benchmark uses [PythDRagoras' classification metrics](https://github.com/myon-bioinformatics/PythDRagoras/blob/0effb65a3c132b876336cc249bca5cb42d99159d/pythdragoras.py#L33) for precision, recall and F1. Its revision is pinned in
[the vendor lock](../vendor.lock.json).
The test suite reruns the complete benchmark offline. The pinned fixture contains only the
Stockholm sequence rows, family names and accessions for the selected families. To reproduce
it, download the linked release and run
`python -S experiments/alignment/evaluate.py --extract Rfam.seed.gz --check`.
The script checks the compressed source SHA-256 and records the SHA-256 of the uncompressed
fixture. [Rfam data licence (CC0)](https://docs.rfam.org/#license).

## Search annotated alignments

```sh
python -S ssis.py annotated-match tests/fixtures/tRNA5.sto --left GUUC --right GA
python -S -m unittest discover -s tests -p test_reference_alignment.py -v
```

The command searches each ungapped sequence for literal forward anchor pairs.
`--min-gap` and `--max-gap` count intervening residues. The JSON reports each
record ID, ungapped hit span, alignment columns and the `#=GC` track slice
across those columns, including internal gaps. Coordinates are 1-based and
inclusive. Select a column track with `--track` (default `SS_cons`).
Supply one Stockholm 1.0 alignment, either one block or blank-separated
blocks with the same sequence IDs and column tracks. Sequence gaps may be
dots or dashes. Other metadata and per-sequence annotations are ignored.

The pinned Infernal example has five rows. Four have the contiguous GUUC/GA
hit at columns 54–59. A second case checks a hit spanning a gap and maps it
onto a second aligned record. For the same five rows, RNA folding reproduces
36 of 105 consensus pairs and proposes 101 additional pairs. This measures
agreement with this consensus. In PDB 1CRN the sulfur-coordinate check
recovers all three deposited disulfide pairs with zero extra pairs.
[Reference data and provenance](../tests/fixtures/SOURCE.md#reference-alignment-and-structural-records)

## Transcript region search

Supply the target records and a query. Outputs cover both orientations of every
target, including records without hits. No translation, ORF or CDS annotation is
required. RNA and DNA use the same search after U/T normalization.

```sh
python -S ssis.py transcript-search tests/fixtures/lin-utr.fa --query UCCCUGAGACCUCAAGUGUGA
python -S ssis.py transcript-search tests/fixtures/lin-utr.fa --query-file tests/fixtures/lin-utr.fa --query-record NM_077515.5 --query-span 825 846
```

The first example finds three 8mer seed patterns in the lin-14 3′ UTR and one
in the lin-28 3′ UTR. The second selects a 22-base region in lin-14 and finds
eight identical consecutive bases in lin-28 (335–342 in this UTR). The match
covers 8/22 of the query. Coordinates start at 1 and include both ends, on the
supplied record; FASTA headers give the offset for these UTR slices.

- `similar` aligns the query as supplied. `reverse_complement` aligns its
  reverse complement against the same forward target. Aligned strings are shown
  in target orientation with U. Both spans always refer to the original
  orientation. The CLI includes the query span relative to the selected region
  and the span in the original query record.
- Smith–Waterman local scoring uses +2 per canonical match, −2 per substitution
  (including ambiguous symbols) and −3 per gap column. The default minimum is
  the smaller of 12 and twice the query length. Scores measure sequence
  alignment. Each hit includes aligned strings, matches, substitutions, gaps,
  identity (matches/alignment columns) and coverage (query bases used/query length).
- The highest-scoring traceback per target endpoint is considered. Ties choose
  the earliest query endpoint and prefer diagonal, up, then left within traceback.
  Hits are selected by descending score, then earlier target end, keeping
  disjoint target spans within each direction. `--top` defaults to ten per
  direction per target; `more_hits` signals another qualifying disjoint site.
  Target records are sorted by their highest reported score. Self-hits are included.
  The implementation handles up to 8 million matrix cells per sequence pair.
- For queries of 18–26 bases with canonical positions 2–8, `seed_patterns`
  independently counts exact 8mer, 7mer-m8, 7mer-A1 and 6mer motifs. Each
  2–7 core site receives its most specific class. Results include up to
  `--top` coordinates per class, complete counts and the omitted count.
  A length-qualified query may simply be an mRNA fragment. These patterns
  do not establish miRNA identity, binding, regulation or expression.
- HTTP and MCP expose the same single-target calculation as `transcript_regions`
  with inline `query` and `target`. The CLI handles multi-record files and
  query selection. [Reference inputs](../tests/fixtures/SOURCE.md#transcript-search)

## RNA base neighbours

```sh
python -S ssis.py base-neighbors tests/fixtures/tRNA5.sto --record tRNA1 --position 31
python -S ssis.py base-neighbors tests/fixtures/tRNA5.sto --record tRNA1 --position 19 --structure tests/fixtures/1ehz-g19-c56.pdb --mapping tests/fixtures/1ehz-g19-c56-map.json
```

Positions count ungapped residues starting at one. Each node also gives its
Stockholm column. In the first example A31 is between G30 and C32, and its
consensus partner is U39 (columns 32 and 40). `next` follows the strand;
`paired` and `spatial-contact` are symmetric relations represented once.
`pair_status` distinguishes a missing SS_cons track, an unpaired column and
a gap at the annotated partner. The parser handles nested WUSS bracket pairs
and crossing pairs with separate bracket or letter families.

The optional PDB or mmCIF overlay (`--structure-format cif` for mmCIF)
uses one explicit record/model/chain mapping. Each entry supplies position,
residue_id (a string including any insertion code), and component. A modified
component also requires its source-supported parent_base. Only mapped positions
are searched. The cutoff defaults to 4 Å. The result gives the closest
altloc-compatible named base N/O atoms and distance, retaining their input IDs.
The example reports G19 N2 to C56 O2 at 2.8174 Å. Missing 3D input gives
`coordinates: null`; a supplied mapping with no qualifying neighbour produces
coordinate metadata and zero contact edges. Distances alone do not assign bonds.

The JSON can be passed directly to ONTO's
[`knowledgegraph.graph_mermaid(result, focus=result["focus"])`](https://github.com/myon-bioinformatics/ONTO/blob/main/knowledgegraph.py).
Node IDs are local to the selected record. The graph describes physical
relationships and can contain cycles; topological ordering is suitable for
dependencies between processing steps.

## Project a search hit or annotation across an alignment

Use the start and end positions on the **ungapped source record**; both are
1-based and inclusive. Supply one aligned record per file in the displayed
orientation. For example, with source `AC-GT` and target `A-TGT`:

```sh
python -S ssis.py project source.fa target.fa --alphabet dna --start 2 --end 4
```

Source positions 3–4 map to target positions 3–4 in alignment columns 4–5.
Source position 2 is opposite a gap, and the target insertion in column 3 is
outside the mapped blocks. A fully deleted interval produces an empty list.
A mismatch still maps by position. The input alignment supplies the correspondence.
To use a search hit, search the ungapped source first and pass the normalized
`span` from the hit. The separate `source_span` counts original characters. RNA and protein use the same convention.

The HTTP endpoint `POST /tools/call` and MCP stdio `tools/call` both accept
the tool name `project_interval` and inline arguments `sequence_a`, `sequence_b`,
`alphabet`, `start` and `end`. The CLI adds FASTA record IDs to the output.

## Search priority

`python -S ssis.py match input.fa --left A --right T --top 10`
scans the input once. It keeps up to ten matching record/pattern pairs by
match count, breaking ties in input order. The JSON gives the total scanned,
matched and omitted pairs and each result's source, record index and first
1-based inclusive span. More hits can reflect a longer record. The count is
an observation, not a probability. For every hit coordinate use the existing
`--jsonl` output. Chunked event streams use that existing output as well.

For optional Jev Choice review, provide `JEV_API_KEY` in the environment and
add `--jev-model MODEL --objective "Review records with repeated hits" --min-confidence 0.8`.
This example threshold is illustrative. The CLI sends at most one request per
shortlisted pair with the objective, pattern ID, hit count and record length.
Sequence text, source paths, record IDs and descriptions are omitted from the
request (choose a shareable objective and pattern ID). Review changes only the
order inside the count-based shortlist. Confident **yes** results come first,
highest confidence first. Below-threshold, unknown and failed judgments keep
their original relative order in the middle. Confident **no** results come
last, strongest negative last. Each row retains the decision, confidence and
routing reason. These scores express the model's judgment about the supplied
objective, not calibrated accuracy. The default search runs offline.

### Local CPU judge experiment

The [Local search review workflow](../.github/workflows/search-review.yml)
reuses the pinned TalkCompress model download, checksum verification and locked
judge environment. It runs a pretrained multilingual MiniLM NLI model locally.
The model reads an evidence sentence containing hit count, record length and
hits per 1,000 characters. It scores whether that sentence entails the user's
objective. Each candidate retains entailment, neutral and contradiction scores;
a higher entailment score puts the candidate earlier. These scores have not been
calibrated for SSIS. This experiment only reorders the supplied shortlist.

To repeat the benchmark or review your own search in the two checked-out repos:

```sh
git clone https://github.com/myon-bioinformatics/TalkCompress.git .talkcompress
git -C .talkcompress checkout 2826357e2fd378438a1bb39c1513b8fe9ef757d7
python3 .talkcompress/scripts/ai_readability.py fetch minilm-l6-xnli-onnx --dest /tmp/ssis-judge
uv sync --project .talkcompress --locked --only-group judge --python 3.12
.talkcompress/.venv/bin/python experiments/search_review/review.py --model-dir /tmp/ssis-judge evaluate
python -S ssis.py match input.fa --left A --right T --top 10 > shortlist.json
.talkcompress/.venv/bin/python experiments/search_review/review.py --model-dir /tmp/ssis-judge review shortlist.json --objective 'The record contains at least five matches.'
```

The six fixed, synthetic English/Japanese objectives each have one matching
record selected in advance. The artifact contains its rank under count,
density, length and NLI ordering, the per-record scores and the model receipt.
The benchmark measures numeric query interpretation on these examples only.
The workflow additionally evaluates two fixed objectives across the five
Infernal records. Synthetic and reference results have separate top-rank and
threshold counts. At 0.5, 0.8 and 0.95, neutral or low-scoring decisions are
deferred and counted by true label. These sample sizes support regression
testing only. Model downloads are needed on first setup. Review itself uses no service or key.

## CLI examples

```sh
python -S ssis.py match input.fa --left AC --right GT --min-gap 1 --jsonl
python -S ssis.py match input.jsonl --sequence-path /payload/sequence --id-path id --patterns examples/patterns.json --jsonl
python -S ssis.py match genome.fa.gz --input-format fasta --chunk-size 65536 --left AC --right GT --min-gap 1 --jsonl
python -S ssis.py nucleotide-features input.fa --alphabet dna --k 3 --codon-frame 0 --jsonl
python -S ssis.py translate input.fa --frame 0 --strand + --jsonl
python -S ssis.py preset input.fa --kind poly-a --min-length 6 --jsonl
python -S ssis.py preset input.fa --kind tsd --repeat-length 4 --min-gap 5 --max-gap 50 --jsonl
python -S ssis.py rna-fold input.fa --min-loop 3 --jsonl
python -S ssis.py protein-ionization input.fa --ph 7 --jsonl
python -S ssis.py preprocess input.fa --alphabet dna --deduplicate sequence --aligned --export-format mega --receipt new-receipt.json > output.meg
python -S ssis.py structure input.cif --input-format cif --cutoff 4 --top 20
python -S ssis.py fetch --operation search --database pubmed --query 'RNA folding' --limit 20
python -S ssis.py fetch --operation records --database structure --ids 1CRN --format cif
python -S ssis.py fetch --operation records --database structure --ids 1CRN --format pdb
```

New record commands use `--input-format` plus the common reader's column/path
options. `--json` (default) requires exactly one result, including one pattern;
`--jsonl` emits results incrementally. A later input error exits 2 and may leave
previously emitted JSONL lines; a prefix does **not** prove whole-input success.
Malformed input, bad option combinations, limits and I/O errors exit 2 without
a Python traceback. Historical batch records and old protein output schemas are intact.

A pattern pack is `{"schema":"sequence-patterns/1","patterns":[...]}`. Each
pattern requires unique nonempty `id`, `left`, `right`; optional fields are
`min_gap`, `max_gap`, `iupac`, `strand`, `max_matches`. Unknown keys, duplicate JSON
keys, nonfinite numbers, booleans as integers and invalid matcher options fail.
At most 100 patterns / 1 Mi characters of pattern JSON are accepted. Pattern
files and inline anchors are mutually exclusive. CLI `--max-matches` caps each
record/pattern (also caps a larger limit supplied in a pack).

## Input contracts and giant records

`SequenceRecord` gains a trailing defaulted `metadata: dict[str, str]`. Existing
positional fields and schema remain compatible. GenBank uses it for `locus`,
`accession`, `version`; it does not encode metadata inside a description.

JSON accepts one object or an array of objects, with a 16 Mi-character document
cap. All records share the document's enclosing line span. JSONL streams nonblank
lines with a 16 Mi-character per-line cap and exact line provenance. `sequence_path`
defaults to the literal key `sequence`; `id_path` and `description_path` are opt-in.
A path is a literal key or an RFC 6901 pointer (`/payload/sequence`, `/items/0/seq`;
`~0` and `~1` escape `~` and `/`). No dotted-path guessing or JSON sniffing. Sequence
text is preserved, including whitespace, for downstream explicit normalization.
Default ids are `record-N`. Duplicate keys, non-string fields and malformed
records fail. Compression uses the same existing extension-based codecs.

GenBank/GenPept is a **best-effort ORIGIN subset**: LOCUS, wrapped DEFINITION,
ACCESSION/VERSION, numbered sequence lines and `//` termination. ORIGIN numbering
must be consecutive. Features, joins/complements, CONTIG-only records, declared
length validation and full GenBank semantics are not implemented. Extensions are
`.gb`, `.gbk`, `.genbank`, `.gp`; explicit format name is `genbank`.

The original `find_sequence_matches` still streams **whole records**. The new
`streaming_matcher.match_chunks` / `match_large_file` APIs keep only a pattern-span
lookbehind plus one chunk. The maximum pattern span defaults to 1,000,000;
file chunks are at most 1 Mi characters (default 65,536). Long unwrapped lines
are read in bounded pieces. FASTA/FASTQ headers and FASTQ `+` headers must fit a
chunk. This explicit mode supports FASTA/FASTQ/text, compression, both strands
and IUPAC, but no pattern packs or tabular inputs.

The new `sequence-match-events/1` output has `match` and per-record `complete`
events. Coordinates remain 1-based inclusive in the forward reference. Source
positions count supplied sequence chunks, excluding FASTA/FASTQ headers,
comments and quality; path input uses universal-newline text. The source hash
covers that supplied sequence-line text, not the whole file. Quality length and
ASCII validity must pass before a FASTQ completion event is emitted. Match
order is chunk completion then strand/start/gap, **not** the original full-record
strand order. Every exact hit is retained, including overlaps and boundary hits.
A limit/error terminates without a completion event for that record. The caller
must exhaust successfully to establish success for the entire file.

## S3 summaries (#29)

```sh
python -S ssis.py summarize-hits hits.csv --gap-merge 10000 --top 3
python -S ssis.py compare a.fa b.fa --alphabet dna --window 21 --step 5 --summary --identity-threshold 90 --min-coverage 50 --top 10
```

CSV clustering uses **distance between consecutive sorted start coordinates**,
with inclusive `<= gap_merge`; `gap_merge=0` disables merging even for duplicates.
Intervals cover the minimum start and maximum input end. The checked-in 5,966-row
example yields 1,246 regions at 10,000 and top counts 49/38/35. Its original file
is never written. The legacy coordinate default is `0-based-half-open`; callers
can select `1-based-inclusive`. Saved coordinates are preserved as-is; this does
not correct the legacy script's historical N-removal/offset behavior or certify
them as genomic coordinates.

Regions rank by count descending, then start/end/source row. Output includes
omitted region/item counts, top back-element frequencies with omitted counts,
and density per Mb. Supply `--sequence-length` for whole-sequence density;
otherwise the denominator is explicitly the observed hit bounding span (not a
whole-chromosome estimate). Empty input has null density. Source row references
are 1-based **data** row enclosing ranges; coordinate sorting may make membership
noncontiguous, so ranges are not exact lists. CSV SHA-256 identifies the source.
Clustering memory is proportional to input hits; only output size is top-bounded.

S2 summaries retain counts for `conserved`, `divergent`, `unknown`. Null identity
or coverage below the threshold is unknown. Consecutive same-class windows join
only when their covered columns touch/overlap. Opposite-class overlapping
windows may yield overlapping regions: these are window-evidence summaries,
not a disjoint biological partition or a homology inference. Source rows refer
to the exact contiguous S2 window range; original sequence hashes are retained.

## Ambiguity candidates and approximation (#30)

```sh
python -S ssis.py candidates input.fa --mode pairwise --limit 1000 --seed 42
python -S ssis.py candidates input.fa --mode sample --limit 100 --seed 42
python -S ssis.py candidates input.fa --mode pairwise --targets targets.fa --rank 4 --seed 42
```

`preserve` keeps IUPAC text; `regex` emits a safe concrete-DNA pattern (no claim
that literal regex matching handles ambiguous target symbols); `exhaustive`
expands all combinations or errors at the cap; `sample` picks unique mixed-radix
indices reproducibly without allocating the full combination space. `pairwise`
is a separate fifth mode, not a seeded-sampling setting. Every ambiguous position
is a factor and each permitted concrete base is a level. All two-position level
pairs are covered; zero/one factors produce the sole sequence/all levels.
Pairwise supports at most 64 factors and fails if the candidate cap prevents
complete coverage. It does not guarantee three-way/full combinatorial coverage
or an optimal minimum candidate set. Seed and generated/omitted counts are saved.

Optional representative selection first computes exact literal candidate hits
against targets as integer bitsets. Greedy Boolean biclique factors yield a
bounded-rank approximation. One candidate per factor-membership signature is
retained. Output records rank/seed, omitted candidates, residual true matrix
bits and exact lost target coverage. This can lose pairwise coverage and genuine
candidate hits, explicitly flagged; it is a screening aid, never a substitute
for exact search. The implementation borrows binary low-rank ideas, not LittleBit
model quantization, scale correction, official kernels or model-quality claims.
FASTA/MEGA syntax is unaffected: generated concrete candidates can be wrapped
in SequenceRecords and passed through the same preprocess/export API.

## Analysis and preprocessing boundaries

Nucleotide GC/AT(U)/entropy denominators exclude ambiguous symbols. K-mers
(`1 <= k <= 6`) skip any window containing ambiguity. Optional codon-frame counts
nonoverlapping triplets with explicit frame 0/1/2 and leftover/excluded counts.
`translate_nucleotide` translates DNA/RNA to protein amino acids using standard genetic code
Table 1 across reading frames (0, 1, 2 or `all`), strands (`+`, `-` or `both`), and optional
`to_stop` truncations, resolving unambiguous IUPAC degenerate codons (such as ACN -> T).
The library `stop_symbol` option accepts a single character (default `*`) for rendering;
stop detection and counts always follow the genetic code, independent of that symbol.
`nucleotide_pairwise` reuses aligned comparison and counts transitions/transversions only for canonical substitutions.
RNA fold accepts canonical RNA, AU/GC and optional GU pairing, default minimum
loop 3, default length cap 300 (library ceiling 1,000). Ties prefer an unpaired
right endpoint, then the smallest partner. It maximizes noncrossing pairs;
it is not a free-energy model, pseudoknot predictor, or validated structure.
Small exhaustive tests compare scores against an independent recurrence.

Protein ionization is a separate output, leaving old simplified-charge outputs
unchanged. It uses Bjellqvist pKa constants, free termini, Henderson–Hasselbalch
fractions and 60 bisection steps over pH 0–14; no canonical root gives null pI.
Only canonical protein symbols are accepted; no ambiguous-residue charge guesses.
Constants and reference examples are cross-checked against
[Bio.SeqUtils.IsoelectricPoint](https://github.com/biopython/biopython/blob/master/Bio/SeqUtils/IsoelectricPoint.py).
No BioPython runtime dependency or copied implementation is used.

Preprocessing normalizes ASCII symbols, optionally U/T, sanitizes unique ids,
filters lengths/ambiguity/id/motif, deduplicates id or sequence hash, and checks
retained aligned lengths when requested. Length filters count aligned columns;
ambiguity fractions exclude gap positions and include missing `?`. Each input
has a transform/filter receipt with hashes and original identity. FASTQ quality
is explicitly removed. CLI requires a **new** receipt path, opened exclusively.
MEGA requires equal nonempty lengths; it never aligns. FASTA↔TSV conversion
remains excluded by the owner's earlier decision.

## Acquisition, structure, and adapters

NCBI client operations have timeout, transfer/decompressed byte caps, <=3/s
pacing, transient-only bounded retry, optional cache, and injectable clock,
sleep and transport. Search pages retain `complete=false` and `next_start` at a
caller cap; duplicate pages/error payloads fail. PubMed ESearch is bounded to
10,000 ids; partition queries beyond that. XML supports article titles, abstracts
and cross-reference ids, not book records or internal entity declarations.
`Client.structure` accepts four-character legacy RCSB ids; extended PDB ids and
MMDB ASN.1 are not implied. Live access is optional, never a CI requirement.

For `fetch --operation records --database structure`, supply exactly one legacy
PDB id; `--format` is `cif` (default) or `pdb`. Output is a JSON
`structure-download/1` envelope containing the downloaded text and provenance,
not a raw coordinate file or geometry report. Sequence records retain default
`fasta` or explicit `genbank`. Other database/format combinations fail before
network I/O. `--format` is not accepted for PubMed, search or summary. Structure
search/summary still use NCBI's structure database and its numeric UIDs, not the
RCSB record-download endpoint or PDB ids.

Structure parsers support PDB fixed-column ATOM/HETATM with explicit elements,
and one mmCIF atom-site loop/data block with quoted/multiline tokens. Missing or
nonfinite coordinates, malformed rows and atom limits fail. No biological
assembly reconstruction or full dictionary validation. Geometry separates
models and incompatible alternate locations; spatial bins find bounded contacts,
residue/contact counts, chain interfaces, model centroids/bounds/extents, water/
metal/hetero contacts, CYS SG disulfide candidates (1.8–2.3 Å), charged side-chain
salt-bridge candidates (<=4 Å). A narrow H-bond candidate subset requires explicit
H attached to N/O (0.5–1.3 Å), oxygen acceptor, D–A <=3.5 Å, H–A <=2.5 Å, angle
>=120°. These are documented heuristic geometry thresholds, not proven bonds or
complete donor/acceptor chemistry. Missing atoms cannot be inferred from absent
records. Source hashes and reported atom references preserve evidence identity.

HTTP: `python -S ssis.py service http` exposes `POST /tools/call` on loopback
port 8765, body `{"name":"match","arguments":{...}}`. It is a simple webhook/API,
not the MCP Streamable HTTP transport. Browser origins and transfer-encoding are
rejected. MCP: `python -S ssis.py service stdio` supports protocol 2025-11-25,
initialize/initialized, ping, tools/list and tools/call, no unsolicited messages.
Both share strict schemas and computation/input/output caps, accept inline data,
and cannot read files or fetch URLs. Tool execution errors are structured;
notifications produce no replies.

To run the container locally, use
`docker compose -f examples/service/compose.yaml up --build --detach`.
The service publishes port 8765 on loopback. Stop it with
`docker compose -f examples/service/compose.yaml down`.
The [Service container workflow](../.github/workflows/service-container.yml)
builds this image, calls the published endpoint, checks the returned coordinates
and the browser-origin rejection, then removes the temporary deployment.

`route_item` uses an explicit known alphabet hint when deterministic validation
suffices. Otherwise an optional classifier gets one atomic question. Important
items escalate, low confidence/unknown/malformed/failed decisions fall back. A
model cannot validate a tool invocation or execute a side effect. `JevClassifier`
implements the official Choice request/answer shape with bounded urllib I/O and
redirect refusal; a model name and API key must be supplied explicitly for live
calls. No key is read or used by tests. Choice is used for route selection;
Noul probabilities and Score rubrics are **not** converted into confidence.
Thresholds must be chosen from downstream evaluation; no default quality claim.
The example uses injected local/Pro handlers. Live llama.cpp and commercial service deployments are optional interoperability work.

## References

- [NCBI GenBank sample record](https://www.ncbi.nlm.nih.gov/genbank/samplerecord/)
- [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25499/)
- [NLM E-utilities parameter guide](https://www.nlm.nih.gov/dataguide/eutilities/utilities.html)
- [Nussinov RNA folding recurrence](https://rna.informatik.uni-freiburg.de/Teaching/index.jsp?toolName=Nussinov)
- [PDBx/mmCIF atom-site dictionary](https://mmcif.wwpdb.org/dictionaries/mmcif_std.dic/Categories/atom_site.html)
- [MEGA format documentation](https://www.megasoftware.net/web_help_12/Part_III_Input_Data_Types_and_File_Format/MEGA_Input_Data_File_Formats/MEGA_Format.htm)
- [MCP lifecycle](https://modelcontextprotocol.io/specification/2025-11-25/basic/lifecycle)
- [MCP tools](https://modelcontextprotocol.io/specification/2025-11-25/server/tools)
- [Official TypeSafe API](https://docs.typesafe.ai/api)

## Inspect deposited 3D coordinates

Export PDB or mmCIF coordinates for one model. With sibling checkouts the same
JSON can be drawn by DRAgoWing and classified by TaxOntOy using ONTO.

```sh
python -S ssis.py structure tests/fixtures/1ehz-g19-c56.pdb --input-format pdb --output graph > model.json
python -S ../DRAgoWing/dragowing.py --structure-graph model.json --embed > model.html
python -S ../TaxOntOy/taxontoy.py structure model.json --onto-root ../ONTO
```

The fixture contains a tRNA residue pair. Try `tests/fixtures/1crn-sulfur.pdb`
for crambin sulfur atoms or supply a complete coordinate file. Choose
`--model ID` for a multi-model file. All selected atoms retain the input XYZ
coordinates in ångströms. `--cutoff` and `--top` control the candidate contacts
between residues. The report includes total and omitted contact counts.

In `structure-graph/1`, a model contains residues and each residue contains atoms.
A symmetric `nearAtom` pair appears once. Its distance and labels describe a
geometric candidate. Node IDs are local to the export. Use source SHA-256,
model, chain, residue ID and atom identity (including alternate location) to
trace a measurement to its input. This workflow requires existing coordinates.

### Polymer guides from observed coordinates

`structure_backbone_paths(graph)` accepts the existing `structure-graph/1` and
returns chain/kind/atom-ID paths for C-alpha (standard protein residues) or
sugar C4' (standard DNA/RNA residues). Adjacent integer residue numbers in the
same chain are connected only within 5 Å (protein) or 9 Å (DNA/RNA); missing,
ambiguous or insertion-coded representatives split paths. These conservative
visual guides are **not chemical bonds**, secondary structure or predictions.
They preserve the deposited coordinates and source identity; unknown modified
residues are not guessed. Use RCSB PDB 3KMD (p53 core domains bound to DNA) as a
real input, not as a synthetic full-length p53 model.

## PDB-independent ideal DNA guide

`python -S ssis.py dna-helix ACGTACGTACGT` returns
`ideal-dna-guide/1` in Angstroms with two explicitly paired antiparallel
5'-to-3' strands. Default radius 10 Å, rise 3.4 Å and 10.5 bases per turn
are approximate B-like guide parameters, not atom coordinates. The
diametrically opposed points omit grooves and residue-specific conformations.
The graph identifies both guide-edge kinds without claiming chemical bonds,
and the output is never passed to the all-atom vacuum evaluator.
DRAgoWing can use the existing graph_figure positions and edges.

## Initial protein backbone from sequence

`protein-backbone SEQUENCE` or `protein-backbone --fasta FILE` creates
an idealized N/CA/C/O initial geometry. Requires the explicitly pinned
PythDRagoras `pythlib.coordinate_frames` provider; no new installed
runtime dependency for other commands. SSIS supplies residue identity and
uniform template parameters; PythDRagoras supplies local-frame placement.
See [the example and limitations](../examples/structure-report.md).
The missing-carbonyl helper returns separately labeled candidate positions,
never experimental replacements.

## Canonical side-chain templates (CCD) and idealized heavy-atom model

Prepare a bank of all twenty standard residue CCD records once:

```sh
python -S ssis.py protein-templates --ccd-dir local-ccd > bank.json
python -S ssis.py protein-templates --fetch --cache .cache/structures/ccd > bank.json
python -S ssis.py protein-templates --fetch --offline --cache .cache/structures/ccd > bank.json
python -S ssis.py protein-heavy --fasta examples/p53-canonical.fasta --templates bank.json
```

Use the explicit pinned sibling PYTHONPATH from the [structure example](../examples/structure-report.md),
including CCCC for acquisition and merged PythDRagoras #113 for rigid placement.
The input is RCSB/wwPDB chemical component definitions, not a complete PDB
protein structure. See https://www.wwpdb.org/data/ccd and
https://www.rcsb.org/docs/programmatic-access/file-download-services.
The original CIF bytes are retained by the existing verified CCCC cache.
Each parsed template records source SHA-256 and a separate parsed payload SHA-256. The canonical expected
heavy-atom graph rejects missing/extra names, missing bonds, unknown
connectivity and nonfinite/absent ideal coordinates. Formal bond order and
aromatic flags are retained, not translated into a force field.

Side chains are rigidly placed using the N/CA/C local basis while original
backbone coordinates and IDs remain untouched. Ring edges, including
proline closure, are retained; anchor and bond-length residuals are reported.
The default 0.35 Å anchor gate is a configurable engineering guard, not a
validated chemical tolerance. Hydrogen, OXT, rotamer search, steric
relaxation, partial charges and force-field parameterization are not
implemented here. This is an initial modeled geometry, not a folded p53.
