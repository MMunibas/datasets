# Digital Discovery archive tools

This package contains three scripts:

| File | Purpose |
| --- | --- |
| `prepare_digital_discovery.py` | Copy the selected calculations and original plotting tables, verify SHA-256 checksums, and run fresh extraction. |
| `extract_dd.py` | Extract full-cluster, HF, correlation and dimer interaction energies for available sizes from 3 through 20. |
| `dd_final.py` | Reproduce the two-panel figure using tables beside the script. Based on the supplied `markus_dd_2.py`. |

Keep the three scripts and this README together when running the preparation
script. Python 3.9 or later is required. Copying, checksums and extraction use
only the Python standard library. Plotting also requires `numpy`, `pandas` and
`matplotlib`.

## Create the archive on pc-bach

Unpack the ZIP, change into the extracted `digital_discovery_tools` directory,
and run:

```bash
python3 prepare_digital_discovery.py \
  --source /cluster/home/chaton/project_many_body/acetone_nbody_3_to_18 \
  --dest /cluster/home/chaton/project_many_body/digital_discovery
```

Add `--plot` to also generate figures from both the original and regenerated
tables. Add `--dry-run` to inspect the inventory first. After an interrupted
copy, repeat the same command with `--resume`; existing files are reused only
when their contents match. Changed destination files are not overwritten.

The default four RHS inputs are taken from `SOURCE/n03/dimer`. If those four
tables are elsewhere, provide `--rhs-dir /their/directory`. To use a different
collected n20 tree, provide `--n20-root /path/to/collected_20_clusters`.

The preparation script copies files, then extracts from the **copies**. It
never runs ORCA. There is no source-deletion operation in these tools.

## Archive contents

| Location | Contents |
| --- | --- |
| `digital_discovery/n03/` through `n19/`, when present | Original sample folders containing cluster, monomer and dimer inputs/outputs. |
| `digital_discovery/n20/200_lig_*/` | Collected n20 cluster, monomer and dimer folders, including repeated local monomer jobs. |
| `digital_discovery/support/coordinates/` | Referenced XYZ inputs that were outside the selected calculation folders. |
| `digital_discovery/coordinate_map.json` | Portable mappings from original input references to copied coordinate files. |
| `digital_discovery/data/` | Six original figure inputs, the three new scripts, and this README. |
| `digital_discovery/data/source_scripts/` | Available original extraction/plotting scripts, including both Markus versions. |
| `digital_discovery/data/reextracted/` | Fresh energy tables, fragment audit, sample statuses and completion reports. |
| `digital_discovery/data/figures/` | Figure PNG/PDF files and numerical statistics, when plotting is run. |
| `digital_discovery/manifest.csv` | Archived filenames, source paths, sizes, modification times and SHA-256 checksums. |
| `digital_discovery/archive_report.json` | Overall copy/extraction status, missing inputs and errors. |

Raw files selected are `.inp`, `.out`, and supporting `.xyz`/`.pdb` files plus
sample `metadata.json`. Cluster folders and monomer/dimer subfolders are
included; trimer/tetramer folders, wavefunctions, scratch files and SLURM logs
are excluded. Input/output bytes are preserved. The coordinate index makes
absolute `xyzfile` references usable during extraction after relocating the
archive.

The six original plotting inputs are copied unchanged:

1. `hf_paircorr_data/cluster_interactions.dat`
2. `n20_energy_extraction/n20_energy_summary.csv`
3. `formation_energies_kcal_mol.csv`
4. `acetone-dimer_cluster_sums.dat`
5. `summed_pycharmm_formation_energy.dat`
6. `review_summed_pycharmm_formation_energy.dat`

The four RHS model/reference tables cannot be reconstructed from the selected
QM files alone. Their original copies are required for the original figure.
Missing tables are reported; existing tables are never substituted silently.

## Verify and reproduce from the archive

After preparation, run from the `digital_discovery` directory:

```bash
python3 data/prepare_digital_discovery.py --verify-only --dest .
python3 data/dd_final.py --no-show
python3 data/dd_final.py --reextracted --no-show
```

Verification uses the archived manifest and does not need the source tree.
Preparation reports `COMPLETE` only when the required sizes and all six original
plot inputs were found, dependencies copied, checksums passed, and fresh
extraction succeeded for all discovered samples. A missing n19 is recorded
without treating it as an error, because the supplied study has no n19 source
table. If `n19/sample_*` exists, its calculations are copied, extracted and
plotted. No missing sizes or observations are synthesized.

Failures return a nonzero exit code and are recorded in reports. `--copy-only`
defers extraction and consequently leaves the overall archive marked
incomplete until the full preparation command is rerun with `--resume`.

Rerun extraction independently:

```bash
python3 data/extract_dd.py --root . --out data/reextracted
```

For a subset, add `--sizes 3-10,20`. This replaces the regenerated tables for
that selected extraction run; it does not merge with earlier selected sizes.
The original plotting tables remain separate. Completed size tables are
checkpointed; progress gives sample numbers and checked output-file counts.

`dd_final.py` defaults to the copied original tables. `--reextracted` selects
the freshly extracted LHS tables while retaining the original RHS tables.
The figure style, axis ranges, fit settings and energy units from the supplied
`markus_dd_2.py` are retained. Inputs are resolved beside `dd_final.py`; no
master-node path is hardcoded in the plotting script.

New figures and logs are not added automatically to the immutable manifest.
Rerunning extraction after relocating the archive can change stored provenance
paths and therefore the checksums of regenerated data. Keep the originally
verified extraction tables as the archival record, or rerun preparation with
`--resume` while the source still exists to refresh its generated-data hashes.

## Energy definitions and validation

Let `H` denote the HF energy, `C = E_MP2 - H` the correlation energy, and
subscripts denote full cluster, monomer, or dimer calculations at unchanged
cluster coordinates. The extractor evaluates

```text
HF interaction       = H_cluster - sum_i H_i
Pair correlation     = sum_(i<j) (C_ij - C_i - C_j)
Sotiris interaction  = HF interaction + Pair correlation
Direct interaction   = E_cluster - sum_i E_i
Dimer interaction sum = sum_(i<j) (E_ij - E_i - E_j)
```

Differences are accumulated with `Decimal` before multiplication by
627.509474 kcal/mol per Hartree. There are no trimer calculations in this
extraction. The n20 compatibility column names retain `formation` to match
the existing plotting format; their values are **frozen-monomer interaction
energies**, without isolated-monomer relaxation energy.

Every accepted sample requires a normally terminated plain MP2 single-point
calculation for its full cluster, all monomers, and every distinct pair.
The extractor checks input method/basis/SCF keywords, neutral singlet geometry,
HF/correlation/final-energy consistency, fragment coordinates and combination
coverage. For collected repeated monomers it requires all 19 copies and checks
their energy agreement before averaging. Method keyword validation does not
claim to compare every possible custom ORCA block setting; archived inputs
remain available for inspection. Geometry tolerances are 1e-6 Angstrom for
smaller clusters and 1e-3 Angstrom for n20, matching the supplied source workflows.

Local validation uses synthetic ORCA-shaped fixtures, including both source
layouts, repeated monomers, relocated XYZ inputs, failed jobs, missing pairs,
checksum tampering and original/regenerated plotting. The real cluster files
must be validated by running the scripts on pc-bach; they were not attached.
