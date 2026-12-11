# Digital Discovery acetone archive

Raw calculations are in n03 through n20, with their sample/cluster names.
Only cluster, monomer and dimer calculations were selected: .inp, .out and
supporting .xyz/.pdb coordinates plus sample metadata. Trimer/tetramer jobs,
wavefunctions, scratch files and SLURM logs were excluded.
Source input/output bytes are preserved. coordinate_map.json resolves external
XYZ dependencies inside this archive without editing original inputs.

data/ contains the six original plotting inputs and dd_final.py, based on
markus_dd_2.py. data/source_scripts/ retains available original analysis scripts.
Fresh extraction results are separate in data/reextracted/.

From the archive directory:

    python3 data/prepare_digital_discovery.py --verify-only --dest .
    python3 data/dd_final.py --no-show
    python3 data/dd_final.py --reextracted --no-show
    python3 data/extract_dd.py --root . --out data/reextracted

Extraction and verification use Python 3.9+ and the standard library.
Plotting also needs numpy, pandas and matplotlib. The original visual settings
are retained; figure outputs go to data/figures/.

No n19 observations are invented. If n19/sample_* exists it is included;
otherwise its absence is recorded. A sample enters a regenerated table only
after its full cluster, all monomers and all n(n-1)/2 dimers pass validation.
For collected n20 data, all 19 local copies per monomer must agree in energy.
Existing flat or single nested monomer jobs are supported as well.

All regenerated values use frozen monomers at their cluster geometries.
The legacy n20 column names contain "formation" for plotting compatibility;
these are interaction energies without isolated-monomer relaxation terms.

manifest.csv records SHA-256 hashes, sizes and source paths. Verification does
not need the source tree. It verifies the archived files in the manifest, not
unlisted new figures or logs. Regenerating tables after moving the archive can
change recorded provenance paths; this intentionally changes those checksums.

Preparation summary: COMPLETE
Missing original plot inputs: []
Extraction exit status: 0
See archive_report.json, copy/extraction logs and data/reextracted/failed_samples.csv.
