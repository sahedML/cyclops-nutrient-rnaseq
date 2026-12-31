#!/usr/bin/env bash
#SBATCH --job-name=cyc_fastp
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
#SBATCH --array=1-7%4
#SBATCH --output=/beegfs/u/bbd8579/cyclops_denovo/assembly/logs/%A_%a.fastp.out
#SBATCH --error=/beegfs/u/bbd8579/cyclops_denovo/assembly/logs/%A_%a.fastp.err

set -euo pipefail

BASE="/beegfs/u/bbd8579/cyclops_denovo"
RAW="$BASE/raw_links"
TRIM="$BASE/trimmed_strict"
REP="$BASE/reports/fastp"
SAMPLES="$BASE/sample_lists/cyclops_samples.txt"

mkdir -p "$TRIM" "$REP"

sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLES" || true)
[[ -n "${sample:-}" ]] || exit 0

R1="$RAW/${sample}_R1_001.fastq.gz"
R2="$RAW/${sample}_R2_001.fastq.gz"

O1="$TRIM/${sample}_R1.trim.fastq.gz"
O2="$TRIM/${sample}_R2.trim.fastq.gz"
U1="$TRIM/${sample}_R1.unpaired.fastq.gz"
U2="$TRIM/${sample}_R2.unpaired.fastq.gz"

HTML="$REP/${sample}.fastp.html"
JSON="$REP/${sample}.fastp.json"

source ~/.bashrc
conda activate bioinfo
which fastp

fastp \
  -i "$R1" \
  -I "$R2" \
  -o "$O1" \
  -O "$O2" \
  --unpaired1 "$U1" \
  --unpaired2 "$U2" \
  --detect_adapter_for_pe \
  --trim_front1 3 \
  --trim_front2 3 \
  --cut_front \
  --cut_tail \
  --cut_window_size 4 \
  --cut_mean_quality 20 \
  --length_required 50 \
  --thread 8 \
  --html "$HTML" \
  --json "$JSON"

echo "Finished trimming $sample"
