import MDAnalysis as mda
from MDAnalysis.coordinates import PDB
import glob
import os

# Find all PDB files matching the pattern
input_pdb_files = sorted(glob.glob("monomer_*.pdb"))

# Loop through each PDB file and modify residue number and chain ID
for input_pdb in input_pdb_files:
    output_pdb = input_pdb.replace(".pdb", "_fixed.pdb")
    
    # Load the PDB file
    u = mda.Universe(input_pdb)

    # Set all residues to resid 1 and chainID to 'A'
    for res in u.residues:
        res.resid = 1
        #res.segid = "A"  # CHARMM uses segid, PDB uses chainID
    
    # Write out the modified structure
    with mda.Writer(output_pdb, multiframe=False) as W:
        W.write(u.atoms)

    print(f"✔ Fixed: {input_pdb} -> {output_pdb}")

