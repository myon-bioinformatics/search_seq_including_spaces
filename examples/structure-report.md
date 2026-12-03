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
candidate integration (candidate providers #130, #47, #258 and #110, not yet verified merged pins;
replace them with the verified merged commits before production use):

| Repository | Revision |
| --- | --- |
| DRAgoWing | `1b3c0e5a097449836519fc8bbe94ea91581a9e96` |
| ascii_artist | `ac8f169fee7da8a789ce57e08f998555c5eb23e1` |
| PySaiyanWeBoo | `73afd827d88a08e9d1fa4913c9de37dfc136be32` |
| CaChereCyCle | `34e8bae395a4bbfcfc7d95b3f0d1c9c1a75c1486` (candidate #47) |
| TalkCompress | `a8fb5030de387b46b077d94398a1f3f039bf8277` (candidate #258) |
| PythDRagoras | `ba9dc023b1a0b497fec98ef12258fd12ac15233a` (candidate #110) |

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

With the pinned CCCC candidate, `--pdb 3KMD` obtains mmCIF through SSIS Client and keeps the exact response bytes in `.cache/structures/*.ccz` (no intermediate text file). `--offline` prohibits network on a cache miss. Legacy PDB via `--format pdb` retains raw REMARK/SEQRES records; mmCIF unobserved/zero-occupancy category rows are retained in observations.json. An absent declaration never proves complete coordinates. Zero or unknown occupancy is excluded from guide selection; the all-atoms view includes the deposited coordinates with a warning. Missing coordinates are not reconstructed. `--parameters forcefield.json` evaluates the existing SSIS vacuum kernel with explicit aligned sites only (256 atom limit); declared missingness requires review and explicit `--allow-partial`, zero or unknown occupancy requires resolution. No inferred forcefield or full p53 vacuum claim. Output JSON/HTML are report artifacts, not source caches. The source binary cache retains exact downloaded bytes. In addition, the parsed cache under .cache/structures/parsed uses TalkCompress TNR1 binary64 rows and CCCC CCZ1 storage. SSIS keeps atom metadata, source hash, unit and missingness separately, linked to the coordinate packet by SHA-256. On a valid cache hit both source parsing and missingness scanning are bypassed. The original bytes are still checked; this is not a claim of zero-copy loading or measured speed/size savings. Corrupt or missing referenced packets fail closed. Update the parsed cache schema when parser semantics change.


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
