#!/usr/bin/env bash
#SBATCH --job-name=cyc_spades
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=/beegfs/u/bbd8579/cyclops_denovo/assembly/logs/%x_%j.out
#SBATCH --error=/beegfs/u/bbd8579/cyclops_denovo/assembly/logs/%x_%j.err

set -euo pipefail

BASE="/beegfs/u/bbd8579/cyclops_denovo"
TRIM="$BASE/trimmed_strict"
SAMPLES="$BASE/sample_lists/spades_controls.txt"
OUTDIR="$BASE/assembly/spades_out"

mkdir -p "$OUTDIR"

eval "$(conda shell.bash hook)"
conda activate spades_env

echo "Conda env: $CONDA_DEFAULT_ENV"
which rnaspades.py

cat "$SAMPLES"

LEFT_FILES=$(awk -v trim="$TRIM" '{printf "%s/%s_R1.trim.fastq.gz,", trim, $0}' "$SAMPLES" | sed 's/,$//')
RIGHT_FILES=$(awk -v trim="$TRIM" '{printf "%s/%s_R2.trim.fastq.gz,", trim, $0}' "$SAMPLES" | sed 's/,$//')

echo "LEFT=$LEFT_FILES"
echo "RIGHT=$RIGHT_FILES"

rnaspades.py \
  -1 "$LEFT_FILES" \
  -2 "$RIGHT_FILES" \
  -t 16 \
  -m 120 \
  -o "$OUTDIR"
