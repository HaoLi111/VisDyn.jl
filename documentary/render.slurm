#!/usr/bin/env bash
#SBATCH --job-name=visdyn_doc
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/documentary/%x-%A_%a.log
set -euo pipefail

export PATH="$HOME/.local/bin:$PATH"
ROOT="$(cd "${SLURM_SUBMIT_DIR:-$(pwd)}" && pwd)"
DOC_DIR="$ROOT/documentary"
export DOC_OUT="${DOC_OUT:-$ROOT/document_results}"
export DOC_WIDTH="${DOC_WIDTH:-1280}"
export DOC_HEIGHT="${DOC_HEIGHT:-720}"
export DOC_FPS="${DOC_FPS:-30}"
export DOC_CRF="${DOC_CRF:-19}"
mkdir -p "$ROOT/logs/documentary" "$DOC_OUT"

if [[ "${DOC_CPU_GL:-0}" == "1" ]]; then
    export LIBGL_ALWAYS_SOFTWARE=1
fi

CH="${1:-${SLURM_ARRAY_TASK_ID:-1}}"
CH_PAD="$(printf '%02d' "$CH")"
SCRIPT=$(ls "$DOC_DIR/${CH_PAD}_"*.jl 2>/dev/null | head -n 1 || true)
[[ -n "$SCRIPT" ]] || { echo "No chapter script for id=$CH_PAD" >&2; exit 1; }

echo "[Slurm] job=${SLURM_JOB_ID:-local} host=$(hostname) cpus=${SLURM_CPUS_ON_NODE:-1} ch=$CH_PAD res=${DOC_WIDTH}x${DOC_HEIGHT}@${DOC_FPS}fps cpu_gl=${DOC_CPU_GL:-0}"
echo "[Slurm] script=$SCRIPT -> $DOC_OUT"
julia --project="$DOC_DIR" -t "${SLURM_CPUS_ON_NODE:-1}" "$SCRIPT"
