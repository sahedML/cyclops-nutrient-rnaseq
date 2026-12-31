#!/usr/bin/env bash
#SBATCH --job-name=salmon_index
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
#SBATCH --output=/beegfs/u/bbd8579/cyclops_denovo/assembly/logs/salmon_index/%j.out
#SBATCH --error=/beegfs/u/bbd8579/cyclops_denovo/assembly/logs/salmon_index/%j.err

set -euo pipefail

# -----------------------------
# Paths
# -----------------------------
BASE="/beegfs/u/bbd8579/cyclops_denovo"
ASM_DIR="$BASE/assembly/rnaSPAdes"
LOGDIR="$BASE/assembly/logs/salmon_index"

TRANSCRIPTS="$ASM_DIR/hard_filtered_transcripts.fasta"
INDEX_DIR="$BASE/salmon/index_hard_filtered"

mkdir -p "$LOGDIR" "$INDEX_DIR"

# -----------------------------
# Environment
# -----------------------------
source /beegfs/u/bbd8579/software/miniforge3/etc/profile.d/conda.sh
conda activate bioinfo

# -----------------------------
# Checks
# -----------------------------
command -v salmon >/dev/null 2>&1 || { echo "ERROR: salmon not found in current environment"; exit 1; }
[[ -f "$TRANSCRIPTS" ]] || { echo "ERROR: transcript FASTA not found: $TRANSCRIPTS"; exit 1; }

echo "=== Salmon version ==="
salmon --version

echo "=== Building Salmon index ==="
echo "Transcript FASTA: $TRANSCRIPTS"
echo "Index directory : $INDEX_DIR"

# For 75 bp+ reads, k=31 is standard and commonly used.
# If your reads are shorter, use a smaller k.
salmon index \
  -t "$TRANSCRIPTS" \
  -i "$INDEX_DIR" \
  -k 31 \
  -p "${SLURM_CPUS_PER_TASK}"

echo "=== Index complete ==="
date
