#!/usr/bin/env bash
#SBATCH --job-name=visdyn_doc_assemble
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=logs/documentary/%x-%j.log
set -euo pipefail

export PATH="$HOME/.local/bin:$PATH"
ROOT="$(cd "${SLURM_SUBMIT_DIR:-$(pwd)}" && pwd)"
export DOC_OUT="${DOC_OUT:-$ROOT/document_results}"
mkdir -p "$ROOT/logs/documentary" "$DOC_OUT"

julia --project="$ROOT/documentary" "$ROOT/documentary/assemble.jl"
