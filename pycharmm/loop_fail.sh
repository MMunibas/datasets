#!/usr/bin/env bash
# Repeatedly run the existing fail.sh, only when your vshort queue is empty.
# This wrapper does not change fail.sh or add a job runtime limit.
set -euo pipefail
shopt -s nullglob

# -------------------- Settings --------------------
ROOT_DIR="${ROOT_DIR:-$HOME/jctc_review/DD}"
PARTITION="vshort"
USER_NAME="$(id -un)"
CHECK_SECONDS="${CHECK_SECONDS:-60}"

# Same success/error checks as your pasted fail.sh. Keep these in sync if
# you later change the checks inside fail.sh.
SUCCESS_PATTERN="ENER EXTERN>"
ERROR_PATTERN="traceback|error|segmentation|abnormal|failed|killed|terminated|nan"
# --------------------------------------------------

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }

[[ "$CHECK_SECONDS" =~ ^[1-9][0-9]*$ ]] || {
    echo "CHECK_SECONDS must be a positive integer." >&2
    exit 1
}
for command in squeue flock grep awk; do
    command -v "$command" >/dev/null || {
        echo "Required command missing: $command" >&2
        exit 1
    }
done
cd "$ROOT_DIR"
[[ -f fail.sh ]] || { echo "Missing $PWD/fail.sh" >&2; exit 1; }
bash -n fail.sh

# Shares the project lock with submit_resume.sh. Do not manually launch
# fail.sh alongside this wrapper: fail.sh itself has no duplicate-job check.
exec 9>"$PWD/.submit_resume.lock"
flock -n 9 || { echo "Another project submission loop is already running." >&2; exit 1; }

wait_for_empty_queue() {
    local snapshot count
    while true; do
        if snapshot=$(squeue -h -u "$USER_NAME" -p "$PARTITION" -o '%i' 2>&1); then
            count=$(awk 'NF {n++} END {print n+0}' <<< "$snapshot")
            if (( count == 0 )); then
                log "$PARTITION queue is empty."
                return 0
            fi
            log "$count jobs remain in $PARTITION; checking again in ${CHECK_SECONDS}s."
        else
            log "squeue failed; waiting before retry: $snapshot"
        fi
        sleep "$CHECK_SECONDS"
    done
}

output_is_complete() {
    local file="$1"
    [[ -f "$file" ]] || return 1
    if grep -Eqi "$ERROR_PATTERN" "$file"; then
        return 1
    fi
    grep -q "$SUCCESS_PATTERN" "$file"
}

scan_outputs() {
    local dir i
    local -a dirs=(set/200_lig_*/dimers/dimer_*/)
    local -a outputs=(result.out result_monomer1.out result_monomer2.out)
    local -a scripts=(run.sh run_monomer1.sh run_monomer2.sh)
    (( ${#dirs[@]} > 0 )) || { echo "No dimer directories found." >&2; exit 1; }

    total=0
    unfinished=0
    for dir in "${dirs[@]}"; do
        for i in "${!outputs[@]}"; do
            [[ -f "$dir${scripts[$i]}" ]] || {
                echo "Missing submission script: $dir${scripts[$i]}" >&2
                exit 1
            }
            total=$((total + 1))
            if ! output_is_complete "$dir${outputs[$i]}"; then
                unfinished=$((unfinished + 1))
            fi
        done
    done
}

round=0
while true; do
    # Also waits for jobs submitted before this wrapper was started. Never
    # inspect/rename an output while its existing job may still be writing.
    wait_for_empty_queue
    scan_outputs
    log "$((total - unfinished))/$total calculations pass the fail.sh checks; $unfinished unfinished."

    if (( unfinished == 0 )); then
        log "All calculations pass. Finished."
        break
    fi

    round=$((round + 1))
    log "Running fail.sh: round $round (no retry cap)."
    if bash fail.sh; then
        log "fail.sh finished its submission pass."
    else
        log "fail.sh returned an error; outputs will be rechecked after the queue drains."
    fi

    # Avoid a tight loop if sbatch rejects every submission. fail.sh's exit
    # status alone cannot establish that all submissions were accepted.
    sleep "$CHECK_SECONDS"
done

