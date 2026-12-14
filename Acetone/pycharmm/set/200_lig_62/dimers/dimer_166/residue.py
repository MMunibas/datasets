import MDAnalysis as mda
from MDAnalysis.coordinates import PDB

# List of input PDB files
input_pdb_files = ["monomer_1.pdb", "monomer_2.pdb"]
output_pdb_files = ["monomer_1_fixed.pdb", "monomer_2_fixed.pdb"]

# Loop through each PDB file and modify residue numbers
for input_pdb, output_pdb in zip(input_pdb_files, output_pdb_files):
    # Load the PDB file
    u = mda.Universe(input_pdb)

    # Modify the residue numbers to be always "1"
    for res in u.residues:
        res.resid = 1

    # Write out the modified PDB file
    with mda.Writer(output_pdb, multiframe=False) as W:
        W.write(u.atoms)

    print(f"PDB file fixed: All residues now have residue number 1 -> {output_pdb}")

