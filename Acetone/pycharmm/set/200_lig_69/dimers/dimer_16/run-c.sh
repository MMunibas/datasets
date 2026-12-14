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

python fix-monomer.py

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

time mpirun -np 1 $my_charmm -i step6_production.inp -o monomer-result.out

# We succeeded, reset trap and clean up normally.
trap - EXIT
exit 0

