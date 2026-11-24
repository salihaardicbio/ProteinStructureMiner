#!/bin/bash
# Run LocalColabFold on your own FASTA file (Ubuntu / WSL2).
#
# Usage:
#   bash run_local_colabfold.sh -i candidates.fasta [-o results_dir] [-m 5] [-r 3] [-x] [-t]
#
# Options:
#   -i  input FASTA (required). One or more protein sequences.
#   -o  output directory (default: ./colabfold_<input name>)
#   -m  number of models, 1-5 (default: 5)
#   -r  number of recycles (default: 3)
#   -x  skip AMBER relaxation (default: relax the top-ranked model; fixes clashes for docking/MD)
#   -t  use PDB templates
#   -h  show this help
#
# Output (in the output directory):
#   predicted_relaxed_structures/   one relaxed top-ranked model (.pdb) per protein (not made with -x)
#   summary.tsv, summary.xlsx       mean pLDDT, pTM, max PAE per protein
#   run.log                         ColabFold log
#   colabfold_raw/                  all other files: ColabFold outputs, cleaned FASTA, ID map
#
# The script:
#   1. cleans the FASTA (short safe IDs, removes '*', skips non-standard residues) via 01_prepare_fasta.py
#   2. runs colabfold_batch (MSAs come from the public MMseqs2 server, so internet is required)
#   3. moves the relaxed top-ranked models to predicted_relaxed_structures/
#   4. writes a summary table (mean pLDDT, pTM, max PAE per sequence) via summarize_colabfold.py
#
# Re-running with the same output directory skips sequences that already finished.

set -euo pipefail

# ---------------- Settings ----------------
COLABFOLD_BIN="$HOME/software/localcolabfold/.pixi/envs/default/bin"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# ------------------------------------------

INPUT=""; OUT_DIR=""; NUM_MODELS=5; NUM_RECYCLE=3; USE_AMBER=1; USE_TEMPLATES=0

usage() { sed -n '2,28p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while getopts "i:o:m:r:xath" opt; do
    case "$opt" in
        i) INPUT="$OPTARG" ;;
        o) OUT_DIR="$OPTARG" ;;
        m) NUM_MODELS="$OPTARG" ;;
        r) NUM_RECYCLE="$OPTARG" ;;
        x) USE_AMBER=0 ;;
        a) USE_AMBER=1 ;;   # old flag, relaxation is now the default
        t) USE_TEMPLATES=1 ;;
        h) usage 0 ;;
        *) usage 1 ;;
    esac
done

[ -z "$INPUT" ] && { echo "ERROR: input FASTA is required (-i)."; usage 1; }
[ -f "$INPUT" ] || { echo "ERROR: file not found: $INPUT"; exit 1; }
[ -x "$COLABFOLD_BIN/colabfold_batch" ] || {
    echo "ERROR: colabfold_batch not found in $COLABFOLD_BIN"
    echo "Run 00_install_localcolabfold.sh first, or edit COLABFOLD_BIN at the top of this script."
    exit 1
}

BASENAME="$(basename "${INPUT%.*}")"
OUT_DIR="${OUT_DIR:-$PWD/colabfold_$BASENAME}"
RAW_DIR="$OUT_DIR/colabfold_raw"
STRUCT_DIR="$OUT_DIR/predicted_relaxed_structures"
mkdir -p "$OUT_DIR"

# Output folders made with the older, flat layout are moved into colabfold_raw/,
# so finished predictions are reused instead of predicted again.
if [ ! -d "$RAW_DIR" ] && ls "$OUT_DIR"/*.done.txt >/dev/null 2>&1; then
    echo "Older output layout found in $OUT_DIR, moving its files into colabfold_raw/ ..."
    mkdir -p "$RAW_DIR"
    find "$OUT_DIR" -mindepth 1 -maxdepth 1 -type f ! -name run.log -exec mv -t "$RAW_DIR" {} +
fi
mkdir -p "$RAW_DIR"
export PATH="$COLABFOLD_BIN:$PATH"

# Avoid clashes between an active conda env and the pixi env
if [ -n "${CONDA_DEFAULT_ENV:-}" ]; then
    echo "NOTE: conda env '$CONDA_DEFAULT_ENV' is active. If you see import errors, run 'conda deactivate' first."
fi

# ---------- 1. Clean the FASTA ----------
CLEAN_FASTA="$RAW_DIR/${BASENAME}_clean.fasta"
python "$SCRIPT_DIR/01_prepare_fasta.py" "$INPUT" "$CLEAN_FASTA"
N_SEQ=$(grep -c '^>' "$CLEAN_FASTA" || true)
[ "$N_SEQ" -eq 0 ] && { echo "ERROR: no sequences left after cleaning."; exit 1; }

# ---------- 2. Detect GPU / CPU ----------
BACKEND=$(python -c "import jax; print(jax.default_backend())" 2>/dev/null || echo "unknown")
echo "JAX backend: $BACKEND"
if [ "$BACKEND" = "gpu" ]; then
    if [ "${UNIFIED_MEM:-1}" = "1" ]; then
        # Memory settings recommended by the LocalColabFold README for WSL2
        # (lets the GPU spill into system RAM; can be very slow or hang when RAM is small)
        export TF_FORCE_UNIFIED_MEMORY="1"
        export XLA_PYTHON_CLIENT_MEM_FRACTION="4.0"
        export XLA_PYTHON_CLIENT_ALLOCATOR="platform"
        export TF_FORCE_GPU_ALLOW_GROWTH="true"
        echo "GPU memory mode: unified (GPU + system RAM). Disable with: UNIFIED_MEM=0 bash run_local_colabfold.sh ..."
    else
        # GPU memory only; ColabFold sets unified memory itself unless overridden here
        export TF_FORCE_UNIFIED_MEMORY="0"
        export XLA_PYTHON_CLIENT_MEM_FRACTION="0.9"
        echo "GPU memory mode: GPU only"
    fi
else
    export JAX_PLATFORMS=cpu
    echo "Running on CPU: expect several minutes to hours per sequence depending on length."
fi

# ---------- 3. Run ColabFold ----------
EXTRA_ARGS=()
if [ "$USE_AMBER" -eq 1 ]; then
    EXTRA_ARGS+=(--amber --num-relax 1)
    # Relaxation runs on CPU by default: GPU relax (--use-gpu-relax) failed under WSL with
    # "Minimization failed after 100 attempts". Set GPU_RELAX=1 to try it anyway.
    [ "$BACKEND" = "gpu" ] && [ "${GPU_RELAX:-0}" = "1" ] && EXTRA_ARGS+=(--use-gpu-relax)
fi
[ "$USE_TEMPLATES" -eq 1 ] && EXTRA_ARGS+=(--templates)

echo
echo "Input:     $INPUT ($N_SEQ sequences after cleaning)"
echo "Output:    $OUT_DIR"
echo "Models:    $NUM_MODELS   Recycles: $NUM_RECYCLE   AMBER: $USE_AMBER   Templates: $USE_TEMPLATES"
echo "Started:   $(date)"
echo

START=$(date +%s)
colabfold_batch \
    --num-models "$NUM_MODELS" \
    --num-recycle "$NUM_RECYCLE" \
    --model-type alphafold2_ptm \
    ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"} \
    "$CLEAN_FASTA" "$RAW_DIR" 2>&1 | tee -a "$OUT_DIR/run.log"
END=$(date +%s)

echo
echo "Finished:  $(date)  (total $(( (END - START) / 60 )) min)"

# ---------- 4. Relaxed top-ranked models -> predicted_relaxed_structures/ ----------
if [ "$USE_AMBER" -eq 1 ]; then
    mkdir -p "$STRUCT_DIR"
    find "$RAW_DIR" -maxdepth 1 -name '*_relaxed_rank_001_*.pdb' -exec mv -f -t "$STRUCT_DIR" {} +
    echo "Relaxed models: $(find "$STRUCT_DIR" -maxdepth 1 -name '*.pdb' | wc -l) in $STRUCT_DIR"
else
    echo "No relaxation (-x used): top-ranked models are $RAW_DIR/*_unrelaxed_rank_001_*.pdb"
fi

# ---------- 5. Summary table ----------
python "$SCRIPT_DIR/summarize_colabfold.py" "$OUT_DIR"
