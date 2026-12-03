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
candidate integration (DRAgoWing #130 candidate, not yet a verified merged pin;
replace it with the verified merged commit before production use):

| Repository | Revision |
| --- | --- |
| DRAgoWing | `1b3c0e5a097449836519fc8bbe94ea91581a9e96` |
| ascii_artist | `40606a5438968a31f3d5c171e3a206f627c4d799` |
| PySaiyanWeBoo | `73afd827d88a08e9d1fa4913c9de37dfc136be32` |

Check out these repositories next to SSIS and verify their HEADs (and use
clean working trees). Example commands for bash:

```sh
python -S ssis.py fetch --operation records --database structure --ids 3KMD --format pdb > 3kmd.json
PYTHONPATH="$PWD:$PWD/../DRAgoWing:$PWD/../ascii_artist:$PWD/../PySaiyanWeBoo" \
  python -S examples/structure_report.py 3kmd.json --out build/3kmd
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
PYTHONPATH="$PWD:$PWD/../DRAgoWing:$PWD/../ascii_artist:$PWD/../PySaiyanWeBoo" \
  python -S -m unittest discover -s examples -p test_structure_report.py -v
```

The small synthetic PDB exercises the actual four APIs. It is not a 3KMD
substitute and does not check WebGL rendering or the live PDB download.
