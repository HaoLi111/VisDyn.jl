#!/usr/bin/env bash
# Queue the case studies as Slurm jobs, so they wait for free cores and the GPU instead of all
# starting at once. A first job installs and precompiles the environment, and the studies start
# only if it succeeds. Logs go to logs/fields/<study>-<job id>.log, figures to results/fields.
#     scripts/fields/queue.sh                   # every study
#     scripts/fields/queue.sh chaos surrogate   # some of them
#     squeue --me                               # the queue; scancel --me empties it
# For Slurm on a single machine see scripts/slurm/install.sh.
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" >/dev/null && pwd)
root=$(cd -- "$here/../.." >/dev/null && pwd)
logs=$root/logs/fields
mkdir -p "$logs"

if (($#)); then
    studies=("$@")
else
    studies=()
    for file in "$here"/*.jl; do
        study=$(basename "$file" .jl)
        [ "$study" = models ] || studies+=("$study")
    done
fi
for study in "${studies[@]}"; do
    [ -f "$here/$study.jl" ] || { echo "No study $here/$study.jl" >&2; exit 1; }
done

# Julia gets one thread per CPU that Slurm gave the job.
julia="julia --project='$here' -t \$SLURM_CPUS_ON_NODE"
submit() {  # submit name command [sbatch options...], printing the job id
    local id
    id=$(sbatch --parsable --job-name="$1" --chdir="$root" --output="$logs/%x-%j.log" \
        "${@:3}" --wrap="$2") || return
    echo "${id%%;*}"
}
queue() {  # queue study [sbatch options...]
    local id
    id=$(submit "$1" "$julia '$here/$1.jl'" --dependency=afterok:"$setup" --kill-on-invalid-dep=yes "${@:2}")
    printf '%-9s %s\n' "$1" "$id"
}

# Precompile with as many workers as the job has CPUs.
setup=$(submit setup "JULIA_NUM_PRECOMPILE_TASKS=\$SLURM_CPUS_ON_NODE $julia -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'" --cpus-per-task=4)
echo "setup     $setup"
gpu=false
for study in "${studies[@]}"; do
    case $study in
        compare) gpu=true ;;
        chaos | data | exact | snaking) queue "$study" --cpus-per-task=2 ;;  # one or two tasks at a time
        *) queue "$study" --cpus-per-task=4 ;;
    esac
done
# compare times the CPU against the GPU, so it goes last and has the whole machine to itself.
if $gpu; then
    if sinfo -h -o %G | grep -q gpu; then
        queue compare --gres=gpu:1 --exclusive
    else
        echo "compare skipped: Slurm has no GPU" >&2
    fi
fi
