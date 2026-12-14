#!/bin/bash
#SBATCH --job-name=ele_solv_lambda_${SLURM_ARRAY_TASK_ID}
#SBATCH --partition=vshort
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2500
##SBATCH --exclude=node[109-124]

#--------------------------------------
# Modules
#--------------------------------------

module load gcc/gcc-9.2.0-openmpi-3.1.4
#module load {MODL}
my_charmm=/home/chaton/charmm/c49a1/build/cmake/charmm

ulimit -s 10420

#--------------------------------------
# Prepare Run
#--------------------------------------

export SLURMFILE=slurm-$SLURM_JOBID.out

#--------------------------------------
# Run jobs
#--------------------------------------

# Dynamically find the `.pdb` file in the current directory
pdb_file=$(ls monomer_2.pdb | head -n 1)

if [[ -z "$pdb_file" ]]; then
    echo "No .pdb file found in the directory: $(pwd)"
    exit 1
fi

# Extract the base name without extension (e.g., `160_lig_9`)
base_name="${pdb_file%.pdb}"

echo "Running CHARMM with PDB file: $pdb_file"

time mpirun -np 1 $my_charmm cnt=$base_name -i step5_production.inp -o monomer2-result.out

# We succeeded, reset trap and clean up normally.
trap - EXIT
exit 0

