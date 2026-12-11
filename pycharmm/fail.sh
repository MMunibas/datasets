#!/bin/bash

# ============================================================
# Resubmit failed / missing / incomplete dimer + monomer jobs
# Success condition: output file must contain "ENER EXTERN>"
# ============================================================

BASE_DIR="set"
USER_NAME="chaton"

MAX_JOBS=500
WAIT_SECONDS=1

LOG_FILE="$BASE_DIR/fail_resubmit.log"

# This catches obvious runtime failures
ERROR_PATTERN="traceback|error|segmentation|abnormal|failed|killed|terminated|nan"

# This is the real success marker for your energy calculation
SUCCESS_PATTERN="ENER EXTERN>"

echo "Failed/missing/incomplete job resubmission" > "$LOG_FILE"
echo "Started at: $(date)" >> "$LOG_FILE"
echo "==========================================" >> "$LOG_FILE"


submit_if_needed () {
    local struct_dir="$1"
    local outfile="$2"
    local runscript="$3"
    local label="$4"

    local output_path="$struct_dir/$outfile"
    local script_path="$struct_dir/$runscript"

    # ------------------------------------------------------------
    # Check whether the submission script exists
    # Example: run.sh, run_monomer1.sh, run_monomer2.sh
    # ------------------------------------------------------------
    if [ ! -f "$script_path" ]; then
        echo "Missing $runscript in $struct_dir" | tee -a "$LOG_FILE"
        return
    fi

    submit_job=false
    reason=""

    # ------------------------------------------------------------
    # Case 1: output file is completely missing
    # ------------------------------------------------------------
    if [ ! -f "$output_path" ]; then
        submit_job=true
        reason="$outfile missing"

    # ------------------------------------------------------------
    # Case 2: output file exists but contains an error pattern
    # ------------------------------------------------------------
    elif grep -Eqi "$ERROR_PATTERN" "$output_path"; then
        submit_job=true
        reason="error pattern found in $outfile"

    # ------------------------------------------------------------
    # Case 3: output file exists but does NOT contain ENER EXTERN>
    # This is the main fix compared to your previous script.
    # ------------------------------------------------------------
    elif ! grep -q "$SUCCESS_PATTERN" "$output_path"; then
        submit_job=true
        reason="no ENER EXTERN> found in $outfile"

    # ------------------------------------------------------------
    # Case 4: output file exists and contains ENER EXTERN>
    # Job is considered successful.
    # ------------------------------------------------------------
    else
        echo "OK $label: $struct_dir" >> "$LOG_FILE"
        submit_job=false
    fi

    # ------------------------------------------------------------
    # Submit the job only if needed
    # ------------------------------------------------------------
    if [ "$submit_job" = true ]; then
        echo "Need $label: $struct_dir ($reason)" | tee -a "$LOG_FILE"

        # --------------------------------------------------------
        # Important:
        # If an old incomplete output file exists, rename it before
        # resubmission. Some scripts do not overwrite existing output.
        # --------------------------------------------------------
        if [ -f "$output_path" ]; then
            mv "$output_path" "${output_path}.bad_$(date +%Y%m%d_%H%M%S)"
            echo "Moved old $outfile to backup" >> "$LOG_FILE"
        fi

        # --------------------------------------------------------
        # Wait until the number of queued/running jobs is below limit
        # --------------------------------------------------------
        while [ "$(squeue -u "$USER_NAME" -h | wc -l)" -ge "$MAX_JOBS" ]; do
            echo "Job limit reached. Waiting $WAIT_SECONDS seconds..." | tee -a "$LOG_FILE"
            sleep "$WAIT_SECONDS"
        done

        # --------------------------------------------------------
        # Submit from inside the job directory
        # --------------------------------------------------------
        (
            cd "$struct_dir" || exit
            sbatch "$runscript"
        ) | tee -a "$LOG_FILE"
    fi
}


# ============================================================
# Loop over all dimer directories
# Example:
# set/200_lig_1/dimers/dimer_1
# set/200_lig_1/dimers/dimer_2
# ...
# ============================================================

for struct_dir in "$BASE_DIR"/200_lig_*/dimers/dimer_*; do
    [ -d "$struct_dir" ] || continue

    submit_if_needed "$struct_dir" "result.out"          "run.sh"          "dimer"
    submit_if_needed "$struct_dir" "result_monomer1.out" "run_monomer1.sh" "monomer1"
    submit_if_needed "$struct_dir" "result_monomer2.out" "run_monomer2.sh" "monomer2"
done

echo "Finished at: $(date)" | tee -a "$LOG_FILE"
