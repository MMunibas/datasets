#!/usr/bin/env bash
# Run on the login node: bash submit_resume.sh
# Resubmit unfinished dimer/monomer jobs without a retry cap until all succeed.
set -euo pipefail
shopt -s nullglob

# -------------------- User settings --------------------
ROOT_DIR="${ROOT_DIR:-$HOME/jctc_review/DD}"
PARTITION="${PARTITION:-vshort}"
CHECK_SECONDS="${CHECK_SECONDS:-60}"
MAX_RUNTIME_MINUTES="${MAX_RUNTIME_MINUTES:-3}"
SUBMIT_USER="$(id -un)"
# -------------------------------------------------------

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }

for setting in CHECK_SECONDS MAX_RUNTIME_MINUTES; do
    value="${!setting}"
    if [[ ! "$value" =~ ^[1-9][0-9]*$ ]]; then
        echo "$setting must be a positive integer." >&2
        exit 1
    fi
    printf -v "$setting" '%d' "$((10#$value))"
done
for command in squeue sbatch scancel flock awk grep readlink; do
    command -v "$command" >/dev/null || {
        echo "Required command missing: $command" >&2
        exit 1
    }
done

cd "$ROOT_DIR"
ROOT_DIR="$(pwd -P)"
MAX_RUNTIME_SECONDS=$((MAX_RUNTIME_MINUTES * 60))
# Only one instance of this submitter may run in this project at a time.
exec 9>"$ROOT_DIR/.submit_resume.lock"
flock -n 9 || { echo "Another submit_resume.sh is already running." >&2; exit 1; }

dirs=(set/200_lig_*/dimers/dimer_*/)
scripts=(run.sh run_monomer1.sh run_monomer2.sh)
outputs=(result.out result_monomer1.out result_monomer2.out)
tags=(dimer mono1 mono2)
declare -A tracked_dirs=()
declare -A cancellation_requested=()
last_queue_check=0
if (( ${#dirs[@]} == 0 )); then
    echo "No dimer directories found under $ROOT_DIR/set." >&2
    exit 1
fi

# Check scripts before submitting anything.
for dir in "${dirs[@]}"; do
    tracked_dirs["$(readlink -f -- "$dir")"]=1
    for script in "${scripts[@]}"; do
        [[ -f "$dir$script" ]] || {
            echo "Missing script: $dir$script" >&2
            exit 1
        }
    done
done

finished() {
    # User's success criterion: the energy output must contain ENER EXTERN>.
    # Reject explicit failures, without matching generic words like "error"
    # that can occur in otherwise normal CHARMM diagnostic text.
    local file="$1"
    [[ -s "$file" ]] || return 1
    grep -q 'ENER EXTERN>' "$file" || return 1
    if grep -Eqi 'Traceback \(most recent call last\)|ABNORMAL TERMINATION|No checkpoint file is loaded|Segmentation fault|(^|[^[:alnum:]_])nan([^[:alnum:]_]|$)' "$file"; then
        return 1
    fi
    return 0
}

elapsed_seconds() {
    # Slurm elapsed time: MM:SS, HH:MM:SS, or D-HH:MM:SS.
    # Ignore unavailable/unrecognized values instead of cancelling blindly.
    local value="$1" days=0 hours=0 minutes=0 seconds=0
    if [[ "$value" == *-* ]]; then
        [[ "$value" =~ ^([0-9]+)-(.+)$ ]] || return 1
        days=$((10#${BASH_REMATCH[1]}))
        value="${BASH_REMATCH[2]}"
    fi
    if [[ "$value" =~ ^([0-9]+):([0-9]+):([0-9]+)$ ]]; then
        hours=$((10#${BASH_REMATCH[1]}))
        minutes=$((10#${BASH_REMATCH[2]}))
        seconds=$((10#${BASH_REMATCH[3]}))
    elif [[ "$value" =~ ^([0-9]+):([0-9]+)$ ]]; then
        minutes=$((10#${BASH_REMATCH[1]}))
        seconds=$((10#${BASH_REMATCH[2]}))
    else
        return 1
    fi
    printf '%s\n' "$((days * 86400 + hours * 3600 + minutes * 60 + seconds))"
}

cancel_overdue_jobs() {
    local snapshot="$1" job_id state elapsed work_dir resolved seconds reply
    while IFS='|' read -r job_id state elapsed work_dir; do
        [[ "$state" == "RUNNING" ]] || continue
        [[ "$job_id" =~ ^[0-9]+(_[0-9]+)?$ ]] || continue
        [[ -z "${cancellation_requested[$job_id]:-}" ]] || continue
        # The queue query already restricts user and partition. Also restrict
        # cancellations to the exact dimer directories enumerated above.
        [[ "$work_dir" == /* ]] || continue
        resolved=$(readlink -f -- "$work_dir") || continue
        [[ -n "${tracked_dirs[$resolved]:-}" ]] || continue
        if ! seconds=$(elapsed_seconds "$elapsed"); then
            log "Cannot parse elapsed time '$elapsed' for job $job_id; leaving it alone."
            continue
        fi
        (( seconds >= MAX_RUNTIME_SECONDS )) || continue
        log "Cancelling job $job_id: runtime $elapsed >= ${MAX_RUNTIME_MINUTES} minutes; $work_dir"
        if reply=$(scancel "$job_id" 2>&1); then
            cancellation_requested[$job_id]=1
            printf '%s\t%s\t%s\t%s\n' "$(date -Is)" "$job_id" "$elapsed" "$work_dir" \
                >> "$ROOT_DIR/cancelled_jobs.tsv"
        else
            log "scancel failed (the job may already have ended): $reply"
        fi
    done <<< "$snapshot"
}

query_queue() {
    last_queue_check=$SECONDS
    # Include elapsed RUN time and working directory; pending wait time is not
    # counted. A failed query must never be interpreted as an empty queue.
    if queue_snapshot=$(squeue -h -u "$SUBMIT_USER" -p "$PARTITION" \
            -o '%i|%T|%M|%Z' 2>&1); then
        cancel_overdue_jobs "$queue_snapshot"
        return 0
    fi
    log "squeue failed; waiting before retry: $queue_snapshot"
    return 1
}

wait_for_empty_queue() {
    local count
    while true; do
        if query_queue; then
            count=$(awk 'NF {n++} END {print n+0}' <<< "$queue_snapshot")
            if (( count == 0 )); then
                log "$PARTITION queue is empty."
                return 0
            fi
            log "$count jobs remain for $SUBMIT_USER in $PARTITION; checking in ${CHECK_SECONDS}s."
        fi
        sleep "$CHECK_SECONDS"
    done
}

submit_one() {
    local dir="$1" script="$2" tag="$3" reply job_id
    while true; do
        # Give each attempt its own scheduler log. Script result.out filenames
        # remain unchanged. Force the partition monitored by this submitter.
        if reply=$(cd "$dir" && sbatch --parsable --partition="$PARTITION" \
                --time="$MAX_RUNTIME_MINUTES" \
                --job-name="$tag" \
                --output="resume_${tag}_slurm-%j.out" "$script" 2>&1); then
            job_id="${reply%%;*}"
            log "Submitted $script in $dir: $reply"
            printf '%s\t%s\t%s\t%s\n' "$(date -Is)" "$dir" "$script" "$job_id" \
                >> "$ROOT_DIR/submission_history.tsv"
            return 0
        fi

        if [[ "$reply" =~ QOSMaxSubmitJobPerUserLimit|QOSMaxSubmitJobsPerUserLimit|AssocMaxSubmitJobLimit|AssocMaxSubmitJobPerUserLimit ]]; then
            log "Submission limit reached for $dir$script. Waiting to retry this same job."
            wait_for_empty_queue
            # Also avoid rapid retries if another partition consumes the quota.
            sleep "$CHECK_SECONDS"
        else
            log "Submission failed; keeping this job for retry: $reply"
            wait_for_empty_queue
            sleep "$CHECK_SECONDS"
        fi
    done
}

log "Runtime limit: $MAX_RUNTIME_MINUTES minutes for jobs in this project's dimer directories."
log "Waiting for existing $PARTITION jobs before inspecting outputs."
wait_for_empty_queue

attempt=0
report="$ROOT_DIR/unfinished_jobs.tsv"
while true; do
    attempt=$((attempt + 1))
    submitted=0
    skipped=0
    printf 'directory\tscript\toutput\n' > "$report"
    log "Starting scan $attempt (no retry cap)."
    for dir in "${dirs[@]}"; do
        for i in "${!scripts[@]}"; do
            # Also check old running jobs during a long submission wave. New
            # jobs additionally have their own scheduler-enforced time limit.
            if (( SECONDS - last_queue_check >= CHECK_SECONDS )); then
                query_queue || true
            fi
            if finished "$dir${outputs[$i]}"; then
                skipped=$((skipped + 1))
                continue
            fi
            printf '%s\t%s\t%s\n' "$dir" "${scripts[$i]}" "${outputs[$i]}" >> "$report"
            submit_one "$dir" "${scripts[$i]}" "${tags[$i]}"
            submitted=$((submitted + 1))
        done
    done
    log "Scan $attempt: skipped $skipped completed calculations; submitted $submitted jobs."
    if (( submitted == 0 )); then
        break
    fi
    log "Waiting for submitted jobs to leave $PARTITION before rechecking results."
    wait_for_empty_queue
done

log "All calculations meet the ENER EXTERN> success check."

