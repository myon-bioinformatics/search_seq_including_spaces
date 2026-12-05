# Observed DNA + p53 (RCSB PDB 3KMD)

3KMD is an X-ray structure of human p53 DNA-binding core domains assembled as a
tetramer on DNA, not a prediction or full-length p53 structure.
Source: https://www.rcsb.org/structure/3KMD (2.15 Å; DOI 10.2210/pdb3KMD/pdb).

The existing SSIS acquisition and structure graph retain the source SHA-256,
model and atom coordinates. DRAgoWing uses scatter3d and supplied polymer paths.
ascii_artist produces the text chain inventory; PSWB supplies the HTML/Plotly host.
There is no new renderer or mandatory runtime dependency.

## Reproduce with explicit sibling checkouts

From the SSIS checkout, use the following exact provider revisions for the
merged provider integration:

| Repository | Revision |
| --- | --- |
| DRAgoWing | `5dc3d1c6f3544f9c1c9a797e121a036185c7b026` (merged #130) |
| ascii_artist | `8a949281b74a78c6f8f11d828cf1c2bbac787a94` |
| PySaiyanWeBoo | `73afd827d88a08e9d1fa4913c9de37dfc136be32` |
| CaChereCyCle | `f413e2478fbc5783b02c1fabd3b7a37cb5fa6d4c` (merged #54; offline ZIP evidence verification) |
| TalkCompress | `348b4cc5214d2195e7589a94a8b5cf3f8641f354` (merged #258) |
| PythDRagoras | `ccdc4a5ad3d9708d8755979342980cfdcadb1757` (merged #122; public coordinate error verification) |

Check out these repositories next to SSIS and verify their HEADs (and use
clean working trees). Example commands for bash:

```sh
PYTHONPATH="$PWD:$PWD/../DRAgoWing:$PWD/../ascii_artist:$PWD/../PySaiyanWeBoo:$PWD/../CaChereCyCle:$PWD/../TalkCompress:$PWD/../PythDRagoras" python -S examples/structure_report.py --pdb 3KMD --out build/3kmd
```

Open `build/3kmd/structure.html` in a browser with the existing PSWB Plotly CDN
available. Select **DNA only**, **PROTEIN only**, **All polymer guides**, or
**All atoms + guides**. Click individual legend entries to inspect chains and
contact candidates. The text table and raw graph, guide and figure JSON are also
written. The fetched input receipt is kept separately to preserve the exact
source coordinates; the report checks its SHA-256 before using it.
No static 3D-to-SVG projection, artificial double-helix rungs, secondary
structure inference or chemical bonds are generated.

## Opt-in integration check

```sh
PYTHONPATH="$PWD:$PWD/../DRAgoWing:$PWD/../ascii_artist:$PWD/../PySaiyanWeBoo:$PWD/../CaChereCyCle:$PWD/../TalkCompress:$PWD/../PythDRagoras" \
  python -S -m unittest discover -s examples -p test_structure_report.py -v
```

The small synthetic PDB exercises the actual provider APIs, and the explicit two-site vacuum reference and missingness gate. It is not a 3KMD
substitute and does not check WebGL rendering or the live PDB download.


## One-command cache and optional vacuum

With the pinned merged CCCC provider, `--pdb 3KMD` obtains mmCIF through SSIS Client and keeps the exact response bytes in `.cache/structures/*.ccz` (no intermediate text file). `--offline` prohibits network on a cache miss. Legacy PDB via `--format pdb` retains raw REMARK/SEQRES records; mmCIF unobserved/zero-occupancy category rows are retained in observations.json. An absent declaration never proves complete coordinates. Zero or unknown occupancy is excluded from guide selection; the all-atoms view includes the deposited coordinates with a warning. Missing coordinates are not reconstructed. `--parameters forcefield.json` evaluates the existing SSIS vacuum kernel with explicit aligned sites only (256 atom limit); declared missingness requires review and explicit `--allow-partial`, zero or unknown occupancy requires resolution. No inferred forcefield or full p53 vacuum claim. Output JSON/HTML are report artifacts, not source caches. The source binary cache retains exact downloaded bytes. In addition, the parsed cache under .cache/structures/parsed uses TalkCompress TNR1 binary64 rows and CCCC CCZ1 storage. SSIS keeps atom metadata, source hash, unit and missingness separately, linked to the coordinate packet by SHA-256. On a valid cache hit both source parsing and missingness scanning are bypassed. The original bytes are still checked; this is not a claim of zero-copy loading or measured speed/size savings. Corrupt or missing referenced packets fail closed. Update the parsed cache schema when parser semantics change.


## Build DNA without PDB, then preview on an integer grid

After setting the same pinned sibling PYTHONPATH above:

```sh
python -S ssis.py dna-helix ACGTACGTACGT
python -S examples/structure_report.py --dna ACGTACGTACGT --preview-step 0.01 --preview-max-error 0.01 --out build/dna
python -S examples/structure_report.py --pdb 3KMD --preview-step 0.01 --preview-max-error 0.01 --out build/3kmd
```

The DNA guide is a B-like idealized residue model with explicit antiparallel
base-pair and backbone guide edges; it is not an atom model or fold
prediction. Both paths use PythDRagoras #110 for identity-basis quantization
(or explicit `--preview-basis svd --preview-rank 2`), TalkCompress #258 TNI1
integer rows and CCCC's verified cache. Preview options never change the
authoritative coordinates, input topology or vacuum evaluation. The preview
has a separate HTML panel, figure and metadata, and observed contact edges
are omitted from the approximate panel. `preview.tni` is independently
restorable using origin, basis, step and point IDs from `preview.json`;
the SHA-256 binds the packet. The same bytes are also stored in CCCC under
the content digest. The maximum allowed error is optional, but when given
excess error fails explicitly. Low-rank loss is included in the measured
error. No automatic selection or physical accuracy guarantee.


## Sequence-derived protein backbone, including p53

`examples/p53-canonical.fasta` is the 393-residue reviewed UniProt P04637-1
canonical sequence (sequence version 4, source https://www.uniprot.org/uniprot/P04637).
Sequence MD5 C133DFCE69F606F20865E9008199F852, SHA-256
e3ca60f18e3b6e98986ad6749215ee3b7a3abc09c191675213d1f243c035c9a3.
It is an input sequence, not deposited coordinates. With the same sibling
PYTHONPATH above:

```sh
python -S ssis.py protein-backbone --fasta examples/p53-canonical.fasta
python -S examples/structure_report.py --protein-fasta examples/p53-canonical.fasta --preview-step 0.01 --preview-max-error 0.01 --out build/p53
python -S examples/structure_report.py --protein AGP --littlebit-rank 1 --out build/peptide
```

The uniform N/CA/C/O template uses PythDRagoras #111 local frames, explicit
internal angles and SSIS canonical residue identities. Default extended
dihedrals are -120/140/180 degrees; explicit scalar or per-residue values
can be passed to the API. Rounded bond parameters follow the scale of
Tien et al., PeerJ 2013, doi:10.7717/peerj.80, not residue-specific force-field
parameters. A 393-residue sequence yields 1572 backbone heavy-atom points.
The same report now includes a separate bounded 2D schematic of the first
up to three residues, using the existing DRAgoWing graph_figure and PSWB
Plotly host. It reuses the actual template atom IDs and peptide edges; the
conventional formal C=O double-line depiction uses existing parallel edge
routing only for display. It is not a second molecular model or projection
of the 3D coordinates. The original model, coordinates and bond list are
unchanged. `protein_schematic_figure(model, start=..., count=...)` selects
a window of up to 12 residues for other consumers. The same existing
ascii_artist inventory table remains alongside the figures.

It is not a folded p53, not all-atom, and cannot be passed to the current
256-atom vacuum calculation as if physically complete. Side chains are optional via the CCD bank below; H,
terminal OXT and steric relaxation remain unimplemented. LittleBit is
an explicitly lossy optional candidate with measured error, not a
compression-size or scientific-accuracy claim.

`propose_missing_backbone_oxygen(graph, observations, requests)` is a
separate explicit-request helper. With valid adjacent backbone anchors
it generates a candidate O position without overwriting the original.
Unknown/zero occupancy, alternate conformers, gaps, absent or degenerate
anchors remain unresolved. It does not infer missingness from numbering.

The existing CI native pytest lane on Python 3.15 stages the six exact merged
provider SHAs above using sparse checkouts and executes the same example
suite under `python -S`. The wrapper verifies checkout HEADs and actual
module paths, then covers both the earlier DNA/PDB examples and the
new protein backbone and candidate regression. No standalone workflow,
manual trigger, live RCSB request or browser screenshot is introduced.


## Add side chains with a cached canonical CCD reference bank

The standard twenty residue topologies are checked against the explicit
CCD atom/bond rows. Source SHA-256 and parsed template SHA-256 are retained.
H and terminal OXT are excluded. PythDRagoras #113 performs the rigid
transfer; SSIS retains all backbone coordinates and reports anchor and
bond residuals. This is not a folded or relaxed protein.

Using the same pinned sibling PYTHONPATH:

```sh
python -S ssis.py protein-templates --fetch > bank.json
python -S ssis.py protein-heavy --fasta examples/p53-canonical.fasta --templates bank.json
python -S examples/structure_report.py --protein-fasta examples/p53-canonical.fasta --ccd-bank bank.json --preview-step 0.01 --preview-max-error 0.01 --out build/p53-heavy
```

Or a single explicitly network-enabled invocation on first use, followed
by offline reuse of the CCCC source cache:

```sh
python -S examples/structure_report.py --protein-fasta examples/p53-canonical.fasta --fetch-ccd --out build/p53-heavy
python -S examples/structure_report.py --protein-fasta examples/p53-canonical.fasta --fetch-ccd --offline --out build/p53-heavy
```

The existing 2D backbone schematic is unchanged, while the existing 3D
graph includes the side-chain heavy atoms and original unique template
edges. The existing native CI lane uses the same pinned six providers
and synthetic all-20 fixture geometry; no live CCD download, validated
rotamers, full molecular energy or browser capture is claimed by that test.


## Explicit real-data benchmark (no live request in normal CI)

Use the same pinned sibling PYTHONPATH above. The benchmark requires a new
output directory so the first acquisition and parsed cache population really
start cold. It then restores the exact source offline, checks the parsed
TNR1/CCZ1 roundtrip bit-for-bit, builds the original and approximate reports
with the same warm parsed cache, and independently restores the TNI1 packet
from CCZ1 to verify marker IDs, guide paths and errors.

```sh
python -S examples/structure_benchmark.py --pdb 3KMD --preview-step 0.01 --preview-max-error 0.01 --out build/3kmd-benchmark
```

`benchmark.json` records the actual source SHA-256, model, counts, Python/OS,
wall-clock seconds and file byte counts. TNR1/parsed CCZ1 cover all parsed
atoms; TNI1/preview cover the selected model only. Compare the raw XYZ
binary64 baseline (24 bytes per point) with TNR1 and TNI1, and include the
preview manifest (point identities, basis, origin, errors) when comparing
restorable preview sizes. Parsed CCZ1 includes metadata; it is not simply
a coordinate-only file. Cache timings include the respective read/write and
integrity checks; nested TNR1 timings must not be added to their parent
timings. Report timings include graph construction and figure/HTML generation,
not browser/WebGL execution. Each run provides one sample, not a throughput
claim; repeat in new output directories to compare variation.

The generated HTML and both figure JSONs are retained for inspection;
the source, parsed and preview caches remain separately verifiable.
The benchmark fails instead of reporting success if exact bytes/float bits,
guide paths, authoritative graph/figure, independent preview restoration or
the maximum error contract disagree. Browser render time is explicitly null.

The existing pinned-provider native pytest lane discovers the new synthetic
benchmark regression automatically; it uses SSIS Client with a deterministic
transport and the real codec/cache/render APIs, not a live RCSB request.
3KMD live retrieval, numerical results and browser rendering have not yet
been measured in the editing environment; do not substitute synthetic results.

### Schematic display frame

The backbone template records explicit formal bond details; the heavy-atom
model already carries reviewed CCD details. The report selects only the
canonical main-chain atom IDs, retains those bond details, and uses the
existing PythDRagoras `restore_coordinate_frame` with an explicit 2D identity
basis and 0.05 display-grid step. The integer local positions are layout
choices, not quantized experimental coordinates. The resulting positions
and existing DRAgoWing routes drive the drawing. No replacement scientific
model or inferred physical bond order is created by the renderer.

### Explicit CI browser evidence

The existing Python 3.15 native CI job can run the real 3KMD benchmark and
browser observation when the PR body contains the literal marker
`[3kmd-benchmark]` **at automatic PR workflow start**. Ordinary PRs, pushes
and schedules do not incur live RCSB/CDN requests or browser provisioning.
The opt-in diagnostic fails if live acquisition or actual rendering fails;
a synthetic test or missing capture is not a successful real-data sample.
No new workflow or SSIS dependency is introduced.

BrowserTestKit is checked out at `2b94a3baaebc56bbae2ebdf7da0d0d1fe24367d1` and its
existing locked optional browser group and `find_browser` /
`write_capture_evidence_cli` APIs are reused. The runner's available Chromium
is selected by BTK; no independent browser installer is added. The application
adapter `examples/structure_browser.py` instruments the actual PSWB
`Plotly.newPlot` call before initialization, compares actual trace IDs,
coordinates and guide metadata to the two figure JSON files, activates the
existing all-atoms view, and captures both panels. The recorded per-panel
promise-settlement durations and two-animation-frame observations are not
GPU completion or screenshot encoding times. Initial original render has
guides visible; the subsequent all-atoms capture is not timed as initial render.
Chromium software WebGL flags, version, Plotly CDN bytes/digest/version,
input hashes and current CI checkout/run identity are recorded. Plotly CDN
remains the existing unpinned PSWB URL; compare only matching bundle digests.

The existing artifact uploader preserves `reports/3kmd-benchmark`, including
`benchmark.json`, original and preview JSON/HTML, source and parsed CCZ1 files,
`browser/browser.json`, and BTK PNGs and `browser/evidence.json`.
The numeric benchmark receipt is not overwritten by browser evidence.
The latter can report partial/failure stages even when no success PNG exists.


## Offline verification of preserved evidence

Archive acquisition and run identity belong to gh_identity. Before expansion,
use CaChereCyCle's `verify_zip_archive(path, sha256=trusted_digest, size=trusted_size)`
to independently verify the ZIP and inventory all members. The digest and size
must come from the preserved CI artifact metadata, not from the ZIP itself.
Extract only the verified regular files into a private new directory; keep the
original archive unchanged. BrowserTestKit's existing `check_capture_evidence`
checks the separate capture receipt (use the original checkout SHA, run ID,
attempt, project and capture set). These are not SSIS implementations.

For the scientific layer, using the merged providers above and the existing
PYTHONPATH, run:

```sh
python -S examples/structure_benchmark.py --verify-directory build/3kmd-benchmark --expected-source-sha256 1b5413c9854d6ec4923bedb7ce4fd50d9e8d39f10c42e2c5e3bb8faacdfec87c
```

The digest in this example is from the preserved 3KMD run 47324484656, artifact
15834983015. For other runs, supply their own trusted source SHA. The verifier
requires existing cache entries (no population or repair), restores the raw
source through CaChereCyCle, compares parsed binary64 bits against a fresh parse,
rebuilds authoritative graph/guide semantics without a renderer, restores the
integer frame through TalkCompress/PythDRagoras and delegates the numerical
metric to PythDRagoras. It checks ordered point identities, all per-point errors,
reported sizes including the manifest and scientific tolerance. It does not
measure or certify browser/GPU timing or authenticate a self-supplied digest.
This is a version-bound domain adapter, not a generic verify.py. xprobe cases
exercise corrupt identity, missing cache, point errors and size disagreement.
The historical original ZIP and its original independent verification script
remain unchanged.
