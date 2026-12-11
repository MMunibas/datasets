Each 200_lig_* directory contains:
  cluster/input.inp, input.out, geometry.xyz
  dimers/m001_002/input.inp, input.out, geometry.xyz (all pairs)
  monomers/m001/local_dimer_XXX_monomer_Y/input.inp, input.out, geometry.xyz

Each cluster has 20 unique monomers. All 19 repeated calculations per monomer are retained,
because the supplied extraction logic averages these consistent copies.
Monomer IDs are coordinate-inferred identities, not original atom-block indices.
Cluster and dimer calculations come from set_001; nested monomer calculations
come from the separate fragment tree. Failed nested dimer jobs are excluded.
Inputs/outputs are copied verbatim under standardized names. Sources are unchanged.
geometry.xyz records input coordinates; no geometry optimization is performed.
All calculations passed the supplied energy/coordinate/completeness checks.
Original source locations and copied locations are recorded in manifest.csv.
For reruns, review original filenames or external dependencies mentioned in inputs.
Any absolute/out-of-tree xyzfile is also retained as referenced_geometry.xyz;
its original reference is listed in manifest.csv and is not rewritten.
Other external resources (for example restart orbitals) are not collected.
