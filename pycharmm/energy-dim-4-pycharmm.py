from pathlib import Path

"""
This script will give you the formation/interaction energy of the dimer this gets the dimer energy and subtract the individual monomer energy and the good thing is that it will also give the sum of the dimer energy which is the cluster energy
"""
# Base directory containing the CHARMM cluster folders
BASE_DIR = Path("/cluster/home/chaton/jctc_review/DD/set")

# Output files
USER_ENERGY_FILE = "review_dimer_charmm_user_energies.dat"
FORMATION_ENERGY_FILE = "review_charmm_formation_energy.dat"
SUMMED_FORMATION_ENERGY_FILE = "review_summed_pycharmm_formation_energy.dat"

# Headers for output files
user_energy_header = f"{'Dimer':<30}{'USER_Energy':<15}\n"
formation_energy_header = f"{'Dimer':<30}{'Formation_Energy':<15}\n"
summed_formation_energy_header = f"{'Cluster':<30}{'Summed_Formation_Energy':<15}\n"

def extract_user_energy_and_formation_energy(base_dir, user_energy_file, formation_energy_file, summed_formation_energy_file):
    """
    Extracts the USER energy from result.out files and computes the formation energy.
    Sums the formation energy for each cluster.
    """
    summed_formation_energies = {}

    with open(user_energy_file, "w") as user_out, open(formation_energy_file, "w") as formation_out:
        # Write headers
        user_out.write(user_energy_header)
        formation_out.write(formation_energy_header)

        # Traverse directories and process result.out files
        for cluster_dir in base_dir.glob("200_lig_*"):
            if not cluster_dir.is_dir():
                continue

            cluster_id = cluster_dir.name
            summed_formation_energy = 0.0

            for dimer_dir in cluster_dir.glob("dimers/dimer_*"):
                result_file = dimer_dir / "result.out"
                result_file1 = dimer_dir / "result_monomer1.out"
                result_file2 = dimer_dir / "result_monomer2.out"
                
                if result_file.exists() and result_file1.exists() and result_file2.exists():
                    dimer_id = dimer_dir.name

                    # Extract USER energy values from the result files
                    def get_user_energy(file_path):
                        with file_path.open() as f:
                            for line in f:
                                if line.startswith("ENER EXTERN>"):
                                    columns = line.split()
                                    if len(columns) >= 6:  # Ensure we have enough columns
                                        try:
                                            return float(columns[6])  # Extract the `USER` energy
                                        except ValueError:
                                            print(f"Invalid USER energy value in {file_path}")
                        return None

                    user_energy_dimer = get_user_energy(result_file)
                    user_energy_monomer1 = get_user_energy(result_file1)
                    user_energy_monomer2 = get_user_energy(result_file2)

                    if user_energy_dimer is not None:
                        # Write USER energy to output file
                        user_out.write(f"{cluster_id}/{dimer_id:<30}{user_energy_dimer:<15.5f}\n")

                        if user_energy_monomer1 is not None and user_energy_monomer2 is not None:
                            # Compute formation energy: ΔE = E_dimer - (E_monomer1 + E_monomer2)
                            formation_energy = user_energy_dimer - (user_energy_monomer1 + user_energy_monomer2)
                            summed_formation_energy += formation_energy

                            # Write formation energy to output file
                            formation_out.write(f"{cluster_id}/{dimer_id:<30}{formation_energy:<15.5f}\n")
                        else:
                            print(f"Missing USER energy in monomer result files for {dimer_dir}")
                    else:
                        print(f"USER energy not found in {result_file}")

                else:
                    print(f"Missing one or more result.out files in {dimer_dir}")

            # Store summed formation energy for the cluster
            summed_formation_energies[cluster_id] = summed_formation_energy
    
    # Write summed formation energies to a file
    with open(summed_formation_energy_file, "w") as summed_out:
        summed_out.write(summed_formation_energy_header)
        for cluster_id, summed_energy in summed_formation_energies.items():
            summed_out.write(f"{cluster_id:<30}{summed_energy:<15.5f}\n")
    
    print(f"CHARMM USER energies collected in {user_energy_file}")
    print(f"CHARMM formation energies collected in {formation_energy_file}")
    print(f"Summed formation energies collected in {summed_formation_energy_file}")

if __name__ == "__main__":
    extract_user_energy_and_formation_energy(BASE_DIR, USER_ENERGY_FILE, FORMATION_ENERGY_FILE, SUMMED_FORMATION_ENERGY_FILE)

