#!/bin/bash
# Full ColabFold pipeline for the HPC. Run on the HEAD NODE, inside tmux:
#
#     tmux new -s colabfold
#     bash run_pipeline.sh -i proteins.fasta            # all sequences
#     bash run_pipeline.sh -i proteins.fasta -t         # timing test: first sequence only
#
# Options:
#   -i  input FASTA (required)
#   -n  run name (default: FASTA file name). Results go to ~/af_runs/<run name>/
#   -m  models per protein, 1-5 (default: 5)
#   -r  recycles (default: 3)
#   -x  skip AMBER relaxation (default: relax the top-ranked model)
#   -p  max proteins predicted at the same time (default: 8)
#   -c  CPU cores per protein (default: 16)
#   -g  GPU use: auto | yes | no (default: auto = request 1 GPU per protein if the partition has GPUs)
#   -P  SLURM partition (default: debug)
#   -t  test mode: predict only the first sequence
#   -h  show this help
#
# Steps:
#   1. install LocalColabFold if missing, download AlphaFold2 weights if missing
#   2. clean the FASTA (01_prepare_fasta.py)
#   3. fetch MSAs from the ColabFold server (head node, needs internet); already fetched ones are skipped
#   4. submit one SLURM array task per protein (02_predict_array.slurm); GPU first, CPU fallback
#   5. submit a summary job that runs automatically when all predictions finish (summarize_colabfold.py)
#
# Output (~/af_runs/<run name>/):
#   predicted_relaxed_structures/   one AMBER-relaxed top-ranked model (.pdb) per protein, nothing else
#   summary.tsv, summary.xlsx       mean pLDDT, pTM, max PAE per protein
#   pipeline.log                    everything this script printed
#   colabfold_raw/                  all other files: ColabFold outputs, msas/, logs/, cleaned FASTA, ID map
#
# Safe to re-run with the same input: finished MSAs and finished predictions are skipped.
# Keep all scripts (00_*, 01_*, 02_*, summarize_colabfold.py, this file) in the same folder.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COLABFOLD_BIN="$HOME/software/localcolabfold/.pixi/envs/default/bin"
PARTITION="debug"

INPUT=""; RUN_NAME=""; NUM_MODELS=5; NUM_RECYCLE=3; USE_AMBER=1
MAX_PARALLEL=8; CPUS=16; TEST_MODE=0; GPU_MODE="auto"

usage() { sed -n '2,35p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while getopts "i:n:m:r:xp:c:g:P:th" opt; do
    case "$opt" in
        i) INPUT="$OPTARG" ;;
        n) RUN_NAME="$OPTARG" ;;
        m) NUM_MODELS="$OPTARG" ;;
        r) NUM_RECYCLE="$OPTARG" ;;
        x) USE_AMBER=0 ;;
        p) MAX_PARALLEL="$OPTARG" ;;
        c) CPUS="$OPTARG" ;;
        g) GPU_MODE="$OPTARG" ;;
        P) PARTITION="$OPTARG" ;;
        t) TEST_MODE=1 ;;
        h) usage 0 ;;
        *) usage 1 ;;
    esac
done

[ -z "$INPUT" ] && { echo "ERROR: input FASTA is required (-i)."; usage 1; }
[ -f "$INPUT" ] || { echo "ERROR: file not found: $INPUT"; exit 1; }
INPUT="$(cd "$(dirname "$INPUT")" && pwd)/$(basename "$INPUT")"

for f in 00_install_localcolabfold.sh 01_prepare_fasta.py 02_predict_array.slurm summarize_colabfold.py; do
    [ -f "$SCRIPT_DIR/$f" ] || { echo "ERROR: $f not found in $SCRIPT_DIR"; exit 1; }
done
command -v sbatch >/dev/null || { echo "ERROR: sbatch not found. Run this on the HPC head node."; exit 1; }

# GPU first: request one GPU per protein when the partition has GPUs (or when forced with -g yes)
PARTITION_GRES="$(sinfo -h -p "$PARTITION" -o "%G" 2>/dev/null | sort -u | tr '\n' ' ' | sed 's/ *$//')"
[ -z "${PARTITION_GRES// /}" ] && echo "WARNING: sinfo shows nothing for partition '$PARTITION'. Check the name with: sinfo"
case "$GPU_MODE" in
    auto) if echo "$PARTITION_GRES" | grep -qi gpu; then USE_GPU=1; else USE_GPU=0; fi ;;
    yes)  USE_GPU=1
          echo "$PARTITION_GRES" | grep -qi gpu || echo "WARNING: partition '$PARTITION' lists no GPUs; SLURM may reject the jobs." ;;
    no)   USE_GPU=0 ;;
    *)    echo "ERROR: -g must be auto, yes or no."; exit 1 ;;
esac
GPU_ARGS=()
[ "$USE_GPU" -eq 1 ] && GPU_ARGS=(--gres=gpu:1)
GPU_RELAX="${GPU_RELAX:-0}"

RUN_NAME="${RUN_NAME:-$(basename "${INPUT%.*}")}"
WORK_DIR="$HOME/af_runs/$RUN_NAME"
RAW_DIR="$WORK_DIR/colabfold_raw"
STRUCT_DIR="$WORK_DIR/predicted_relaxed_structures"
MSA_DIR="$RAW_DIR/msas"
LOG_DIR="$RAW_DIR/logs"
mkdir -p "$WORK_DIR"

# Runs made with the older layout (msas/, predictions/, logs/ directly in the run folder)
# are moved into colabfold_raw/, so their MSAs and finished predictions are reused.
if [ -d "$WORK_DIR/msas" ] || [ -d "$WORK_DIR/predictions" ]; then
    echo "Older run layout found in $WORK_DIR, moving it into colabfold_raw/ ..."
    mkdir -p "$RAW_DIR"
    for d in msas logs; do
        if [ -d "$WORK_DIR/$d" ] && [ ! -e "$RAW_DIR/$d" ]; then mv "$WORK_DIR/$d" "$RAW_DIR/$d"; fi
    done
    if [ -d "$WORK_DIR/predictions" ]; then
        find "$WORK_DIR/predictions" -mindepth 1 -maxdepth 1 -exec mv -t "$RAW_DIR" {} +
        rmdir "$WORK_DIR/predictions"
    fi
    for f in cleaned.fasta cleaned_id_map.tsv a3m_list.txt msa_missing.fasta; do
        if [ -f "$WORK_DIR/$f" ]; then mv "$WORK_DIR/$f" "$RAW_DIR/"; fi
    done
fi
mkdir -p "$MSA_DIR" "$LOG_DIR"
[ "$USE_AMBER" -eq 1 ] && mkdir -p "$STRUCT_DIR"

# Log everything this script prints
exec > >(tee -a "$WORK_DIR/pipeline.log") 2>&1

step() { echo; echo "=== [$(date '+%H:%M:%S')] $* ==="; }

echo "ColabFold pipeline started $(date)"
echo "Input:    $INPUT"
echo "Run dir:  $WORK_DIR"
echo "Settings: models=$NUM_MODELS recycles=$NUM_RECYCLE amber=$USE_AMBER parallel=$MAX_PARALLEL cpus=$CPUS test=$TEST_MODE"
if [ "$USE_GPU" -eq 1 ]; then
    echo "Device:   GPU requested (1 per protein) on partition '$PARTITION'; tasks fall back to CPU if it is unusable"
elif [ "$GPU_MODE" = "no" ]; then
    echo "Device:   CPU only on partition '$PARTITION' (GPU switched off with -g no)"
else
    echo "Device:   CPU only on partition '$PARTITION' (no GPUs found; partition GRES: ${PARTITION_GRES:-none})"
fi

# ---------- 1. Install + weights ----------
step "1/5 Checking LocalColabFold installation"
if [ ! -x "$COLABFOLD_BIN/colabfold_batch" ]; then
    echo "Not installed yet, installing (this takes a while)..."
    bash "$SCRIPT_DIR/00_install_localcolabfold.sh"
fi
export PATH="$COLABFOLD_BIN:$PATH"
echo "colabfold_batch: $(command -v colabfold_batch)"

# colabfold.download skips weights that finished downloading before, so it is safe to call every time.
# If a download hangs: Ctrl+C, delete ~/.cache/colabfold/params (partial files), and re-run.
echo "Checking AlphaFold2 weights (~3.5 GB download the first time)..."
python -m colabfold.download || echo "WARNING: weight download failed; compute jobs will try to download them."

# ---------- 2. Clean FASTA ----------
step "2/5 Cleaning FASTA"
CLEAN_FASTA="$RAW_DIR/cleaned.fasta"
python "$SCRIPT_DIR/01_prepare_fasta.py" "$INPUT" "$CLEAN_FASTA"
N_SEQ=$(grep -c '^>' "$CLEAN_FASTA" || true)
[ "$N_SEQ" -eq 0 ] && { echo "ERROR: no sequences left after cleaning."; exit 1; }

# ---------- 3. MSAs ----------
step "3/5 Fetching MSAs from the ColabFold server"
MISSING_FASTA="$RAW_DIR/msa_missing.fasta"
python - "$CLEAN_FASTA" "$MSA_DIR" "$MISSING_FASTA" "$TEST_MODE" <<'PYEOF'
import os
import sys

clean_fasta, msa_dir, missing_fasta, test_mode = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4] == "1"
records, seq_id, seq = [], None, []
with open(clean_fasta) as handle:
    for line in handle:
        line = line.strip()
        if line.startswith(">"):
            if seq_id:
                records.append((seq_id, "".join(seq)))
            seq_id, seq = line[1:], []
        elif line:
            seq.append(line)
if seq_id:
    records.append((seq_id, "".join(seq)))
if test_mode:
    records = records[:1]

missing = [(i, s) for i, s in records if not os.path.exists(os.path.join(msa_dir, f"{i}.a3m"))]
with open(missing_fasta, "w") as out:
    for i, s in missing:
        out.write(f">{i}\n{s}\n")
print(f"Sequences in this run: {len(records)}, MSAs already present: {len(records) - len(missing)}, to fetch: {len(missing)}")
PYEOF

if [ -s "$MISSING_FASTA" ]; then
    colabfold_batch --msa-only "$MISSING_FASTA" "$MSA_DIR"
fi

# List of a3m files for this run (test mode: first sequence only)
A3M_LIST="$RAW_DIR/a3m_list.txt"
: > "$A3M_LIST"
while read -r seq_id; do
    if [ -f "$MSA_DIR/$seq_id.a3m" ]; then
        echo "$MSA_DIR/$seq_id.a3m" >> "$A3M_LIST"
    else
        echo "WARNING: no MSA for $seq_id, it will be skipped."
    fi
done < <(grep '^>' "$CLEAN_FASTA" | sed 's/^>//' | { [ "$TEST_MODE" -eq 1 ] && head -1 || cat; })

N_TASKS=$(wc -l < "$A3M_LIST")
[ "$N_TASKS" -eq 0 ] && { echo "ERROR: no MSA files available, nothing to predict."; exit 1; }
echo "Proteins to predict: $N_TASKS"

# ---------- 4. Submit predictions ----------
step "4/5 Submitting prediction jobs"
ARRAY_JOB=$(sbatch --parsable \
    --partition="$PARTITION" \
    --cpus-per-task="$CPUS" \
    ${GPU_ARGS[@]+"${GPU_ARGS[@]}"} \
    --array=1-"$N_TASKS"%"$MAX_PARALLEL" \
    --output="$LOG_DIR/predict_%A_%a.out" \
    --error="$LOG_DIR/predict_%A_%a.err" \
    --export=ALL,COLABFOLD_BIN="$COLABFOLD_BIN",WORK_DIR="$WORK_DIR",MSA_LIST="$A3M_LIST",RAW_DIR="$RAW_DIR",STRUCT_DIR="$STRUCT_DIR",NUM_MODELS="$NUM_MODELS",NUM_RECYCLE="$NUM_RECYCLE",USE_AMBER="$USE_AMBER",GPU_RELAX="$GPU_RELAX" \
    "$SCRIPT_DIR/02_predict_array.slurm")
ARRAY_JOB="${ARRAY_JOB%%;*}"
echo "Prediction array job: $ARRAY_JOB ($N_TASKS tasks, max $MAX_PARALLEL at once)"

# ---------- 5. Summary job (runs after all predictions end) ----------
step "5/5 Submitting summary job"
SUMMARY_JOB=$(sbatch --parsable \
    --partition="$PARTITION" \
    --job-name=colabfold_summary \
    --cpus-per-task=1 --mem=2G \
    --dependency=afterany:"$ARRAY_JOB" \
    --output="$LOG_DIR/summary_%j.out" \
    --wrap="$COLABFOLD_BIN/python $SCRIPT_DIR/summarize_colabfold.py $WORK_DIR")
SUMMARY_JOB="${SUMMARY_JOB%%;*}"
echo "Summary job: $SUMMARY_JOB (starts when job $ARRAY_JOB is finished)"

if [ "$USE_AMBER" -eq 1 ]; then
    BEST_MODELS="$STRUCT_DIR/                    # one relaxed top-ranked model per protein"
else
    BEST_MODELS="$RAW_DIR/*_unrelaxed_rank_001_*.pdb    # -x used: no relaxation, top models stay here"
fi

cat <<EOF

All jobs submitted. You can close this terminal/tmux now; the jobs keep running.

Monitor:
  squeue -u \$USER                                  # PD = waiting, R = running
  tail -f $LOG_DIR/predict_${ARRAY_JOB}_1.out       # follow the first protein
  ls $RAW_DIR/*.done.txt 2>/dev/null | wc -l        # finished proteins
  scancel $ARRAY_JOB                                # cancel everything if needed

Results (when done):
  $WORK_DIR/summary.tsv  and  summary.xlsx
  $BEST_MODELS

Re-run the same command later to retry failed proteins; finished ones are skipped.
EOF
