#!/bin/bash
#SBATCH --job-name=ele_solv_lambda_${SLURM_ARRAY_TASK_ID}
#SBATCH --partition=vshort
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=500
##SBATCH --exclude=node[109-124]

#--------------------------------------
# Modules
#--------------------------------------


source ~/miniconda3/etc/profile.d/conda.sh
conda activate asparagus-dec9

export PYCHARMMPATH=/cluster/home/chaton/ASPARAGUS/Asparagus_PyCHARMM/c49b1-dev
export PYTHONPATH=$PYCHARMMPATH/tool/pycharmm:$PYTHONPATH
export CHARMM_LIB_DIR=$PYCHARMMPATH/lib/
export CHARMM_DATA_DIR=$PYCHARMMPATH/test/data/

export LD_LIBRARY_PATH=/lib64:$PYCHARMMPATH/lib:$LD_LIBRARY_PATH
export LD_PRELOAD=/lib64/libstdc++.so.6

export PYTHONPATH=/cluster/home/chaton/ASPARAGUS/Asparagus_PyCHARMM/Asparagus:$PYTHONPATH


ulimit -s 10420

#--------------------------------------
# Prepare Run
#--------------------------------------

export SLURMFILE=slurm-$SLURM_JOBID.out
#rm result.out
#rm result_monomer1.out
#rm result_monomer2.out

python run_dcm1.py > result.out
#python run_dcm-monomer1.py > result_monomer1.out
#python run_dcm-monomer2.py > result_monomer2.out

# We succeeded, reset trap and clean up normally.
trap - EXIT
exit 0

