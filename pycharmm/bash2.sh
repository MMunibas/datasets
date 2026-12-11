#!/bin/bash

# Source files to copy
#source_files="run.sh run_monomer1.sh run_monomer2.sh dd_ace.json residue.py run_dcm1.py run_dcm-monomer1.py run_dcm-monomer2.py lig.top lig.par"
source_files="dd_ace.json"

# Target directories pattern
target_dirs="set/200_lig_*/dimers/dimer_*/"

# Loop through each target directory and copy files
for dir in $target_dirs; do
    if [ -d "$dir" ]; then
        echo "Copying files to: $dir"

        cp -r $source_files "$dir" || {
            echo "Failed to copy files to $dir"
            exit 1
        }

        echo "Files copied successfully to: $dir"
    else
        echo "Directory does not exist: $dir"
    fi
done

echo "All files copied."
