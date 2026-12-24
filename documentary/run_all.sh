#!/usr/bin/env bash
# Queue the VisDyn.jl OpenGL Documentary on Slurm.
# Outputs: document_results/*.mp4, document_results/posters/*.png, document_results/footnotes.md
#
# Examples:
#   ./documentary/run_all.sh                     # full 12-chapter render on GPU (--gres=gpu:1)
#   ./documentary/run_all.sh 1 4 11              # render selected chapters only
#   ./documentary/run_all.sh --cpu-gl            # software OpenGL (llvmpipe, 0 GPU)
#   ./documentary/run_all.sh --poster --cpu-gl   # 1 poster PNG per chapter (fast preview)
#   DOC_WIDTH=1920 DOC_HEIGHT=1080 ./documentary/run_all.sh
set -euo pipefail

DOC_DIR="$(cd -- "$(dirname -- "$0")" && pwd)"
ROOT="$(cd -- "$DOC_DIR/.." && pwd)"
mkdir -p "$ROOT/logs/documentary" "$ROOT/document_results"

CPU_GL=0
POSTER=0
CH_LIST=()
for arg in "$@"; do
    case "$arg" in
        --cpu-gl) CPU_GL=1 ;;
        --poster) POSTER=1 ;;
        *) CH_LIST+=("$arg") ;;
    esac
done
if ((${#CH_LIST[@]} == 0)); then
    ARRAY_SPEC="1-12"
else
    ARRAY_SPEC="$(IFS=,; echo "${CH_LIST[*]}")"
fi

# 1. Precompile environment once if Manifest.toml is missing (CPU-only, fast).
if [[ ! -f "$DOC_DIR/Manifest.toml" || "${DOC_FORCE_SETUP:-0}" == "1" ]]; then
    SETUP_ID=$(sbatch --parsable --job-name=visdyn_doc_setup \
        --chdir="$ROOT" --cpus-per-task=2 --mem=6G --time=00:20:00 \
        --output="$ROOT/logs/documentary/%x-%j.log" \
        --wrap="export PATH=\"\$HOME/.local/bin:\$PATH\"; julia --project='$DOC_DIR' -t 2 -e 'using Pkg; Pkg.develop(path=\"$ROOT\"); Pkg.instantiate(); Pkg.precompile()'")
    echo "setup    job $SETUP_ID"
    DEP_ARGS=(--dependency="afterok:$SETUP_ID" --kill-on-invalid-dep=yes)
else
    echo "setup    skipped (Manifest.toml exists; set DOC_FORCE_SETUP=1 to rebuild)"
    DEP_ARGS=()
fi

# 2. Submit OpenGL render array (GPU by default, or llvmpipe with --cpu-gl).
EXTRA_SBATCH=(--array="$ARRAY_SPEC" "${DEP_ARGS[@]}")
EXPORTS="ALL,DOC_CPU_GL=$CPU_GL,DOC_POSTER_ONLY=$POSTER"
[[ -n "${DOC_WIDTH:-}"  ]] && EXPORTS="$EXPORTS,DOC_WIDTH=$DOC_WIDTH"
[[ -n "${DOC_HEIGHT:-}" ]] && EXPORTS="$EXPORTS,DOC_HEIGHT=$DOC_HEIGHT"
[[ -n "${DOC_FPS:-}"    ]] && EXPORTS="$EXPORTS,DOC_FPS=$DOC_FPS"
[[ -n "${DOC_CRF:-}"    ]] && EXPORTS="$EXPORTS,DOC_CRF=$DOC_CRF"
[[ -n "${DOC_OUT:-}"    ]] && EXPORTS="$EXPORTS,DOC_OUT=$DOC_OUT"

if ((CPU_GL == 0)) && sinfo -h -o %G | grep -q gpu; then
    EXTRA_SBATCH+=(--gres=gpu:1)
    MODE="GPU (RTX 4090 / EGL)"
else
    MODE="CPU OpenGL (Mesa llvmpipe)"
fi

RENDER_ID=$(sbatch --parsable "${EXTRA_SBATCH[@]}" --chdir="$ROOT" \
    --export="$EXPORTS" "$DOC_DIR/render.slurm")
echo "render   job $RENDER_ID  [chapters $ARRAY_SPEC | $MODE | poster=$POSTER]"

# 3. Assemble final master film once all chapters succeed (skip for poster-only).
if ((POSTER == 0)); then
    ASM_ID=$(sbatch --parsable --dependency="afterok:$RENDER_ID" --kill-on-invalid-dep=yes \
        --chdir="$ROOT" --export="ALL${DOC_OUT:+,DOC_OUT=$DOC_OUT}" "$DOC_DIR/assemble.slurm")
    echo "assemble job $ASM_ID  -> document_results/visdyn_documentary.mp4"
fi
echo "Monitor: squeue --me   |   Logs: logs/documentary/"
