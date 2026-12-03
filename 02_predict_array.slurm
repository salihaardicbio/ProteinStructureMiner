#!/bin/bash
# Structure prediction, one SLURM array task per sequence (.a3m file).
# GPU first: if the job has a usable GPU (run_pipeline.sh requests one automatically when the
# partition has GPUs), ColabFold runs on it; otherwise the task falls back to CPU.
# Normally submitted by run_pipeline.sh, which passes the settings below as environment variables.
#
# Output of each task:
#   $STRUCT_DIR/<id>_relaxed_rank_001_*.pdb   the AMBER-relaxed top-ranked model (only file kept here)
#   $RAW_DIR/<id>_*                           everything else ColabFold writes (scores, PAE, plots, ...)
#
#SBATCH --job-name=colabfold
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16               # CPU threads per prediction (GPU: request with --gres, see run_pipeline.sh -g)
#SBATCH --mem=32G                        # increase for sequences > ~800 aa
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

# ---------------- Settings (environment variables override these defaults) ----------------
COLABFOLD_BIN="${COLABFOLD_BIN:-$HOME/software/localcolabfold/.pixi/envs/default/bin}"
WORK_DIR="${WORK_DIR:-$HOME/af_runs}"
RAW_DIR="${RAW_DIR:-$WORK_DIR/colabfold_raw}"
STRUCT_DIR="${STRUCT_DIR:-$WORK_DIR/predicted_relaxed_structures}"
MSA_LIST="${MSA_LIST:-$RAW_DIR/a3m_list.txt}"
NUM_MODELS="${NUM_MODELS:-5}"            # 1-5
NUM_RECYCLE="${NUM_RECYCLE:-3}"
USE_AMBER="${USE_AMBER:-1}"              # 1 = AMBER-relax the top-ranked model, 0 = skip
GPU_RELAX="${GPU_RELAX:-0}"              # 1 = run the AMBER relaxation on the GPU too (default: CPU, more robust)
# -------------------------------------------------------------------------------------------

export PATH="$COLABFOLD_BIN:$PATH"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

# ---------- GPU first, CPU fallback ----------
DEVICE="cpu"
DEVICE_NAME="CPU ($SLURM_CPUS_PER_TASK threads)"
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
    if [ "$(python -c 'import jax; print(jax.default_backend())' 2>/dev/null)" = "gpu" ]; then
        DEVICE="gpu"
        DEVICE_NAME="GPU ($(nvidia-smi --query-gpu=name --format=csv,noheader | head -1))"
    else
        echo "WARNING: a GPU is visible but JAX cannot use it (CUDA / driver mismatch?). Falling back to CPU."
    fi
fi
if [ "$DEVICE" = "cpu" ]; then
    export JAX_PLATFORMS=cpu             # no usable GPU: skip CUDA probing
fi
# Optional thread cap for JAX. If the job dies with "Unknown flags in XLA_FLAGS", leave this commented out.
# export XLA_FLAGS="--xla_cpu_multi_thread_eigen=true intra_op_parallelism_threads=$SLURM_CPUS_PER_TASK"

A3M_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MSA_LIST")
NAME=$(basename "$A3M_FILE" .a3m)
mkdir -p "$RAW_DIR"

# Move the relaxed top-ranked model to STRUCT_DIR (the only file kept there)
collect_relaxed_model() {
    [ "$USE_AMBER" -eq 1 ] || return 0
    mkdir -p "$STRUCT_DIR"
    local found=0
    for pdb in "$RAW_DIR/${NAME}"_relaxed_rank_001_*.pdb; do
        [ -e "$pdb" ] || continue
        mv -f "$pdb" "$STRUCT_DIR/"
        found=1
    done
    if [ "$found" -eq 0 ] && ! ls "$STRUCT_DIR/${NAME}"_relaxed_rank_001_*.pdb >/dev/null 2>&1; then
        echo "WARNING: no relaxed model found for $NAME (check this task's .err log)"
    fi
}

# Skip sequences that already finished (lets you resubmit safely after a crash)
if [ -e "$RAW_DIR/${NAME}.done.txt" ]; then
    echo "$NAME already done, skipping."
    collect_relaxed_model
    exit 0
fi

EXTRA_ARGS=()
[ "$USE_AMBER" -eq 1 ] && EXTRA_ARGS+=(--amber --num-relax 1)
[ "$USE_AMBER" -eq 1 ] && [ "$DEVICE" = "gpu" ] && [ "$GPU_RELAX" = "1" ] && EXTRA_ARGS+=(--use-gpu-relax)

echo "Task $SLURM_ARRAY_TASK_ID: $NAME on $(hostname), $DEVICE_NAME, started $(date)"
echo "Models: $NUM_MODELS  Recycles: $NUM_RECYCLE  AMBER: $USE_AMBER"
START=$(date +%s)

colabfold_batch \
    --num-models "$NUM_MODELS" \
    --num-recycle "$NUM_RECYCLE" \
    --model-type alphafold2_ptm \
    ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"} \
    "$A3M_FILE" "$RAW_DIR"

collect_relaxed_model
echo "Finished $NAME at $(date) ($(( ($(date +%s) - START) / 60 )) min)"
