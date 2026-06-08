#!/usr/bin/env bash
# ==============================================================================
# AfriPON — Step 1: Extract per-sample VCFs
# ==============================================================================
#
# Purpose:
#   Extract a single-sample VCF for each of the 449 African normal samples
#   from the multi-sample per-chromosome VCFs (chr1–chr22). The 22 per-
#   chromosome VCFs are merged into one genome-wide per-sample VCF.
#
# Input:
#   data/bams/chr{1..22}.vcf.gz   — Multi-sample chromosome VCFs
#   data/sample_list.txt          — CSV with sample metadata; col 2 = alias
#
# Output:
#   results/per_sample_vcfs/{SAMPLE}.vcf.gz(.tbi)
#
# Tool:
#   GATK 4.2.4.1 SelectVariants + MergeVcfs
#
# SLURM:
#   Array: one task per sample (449 total), 10 concurrent, 6 h per task.
#   To submit: sbatch step1_extract_per_sample_vcfs.sh
#   To rerun failed tasks only: sbatch --array=<ids> step1_extract_per_sample_vcfs.sh
#
# Note:
#   The workflow is idempotent — already-complete samples are skipped.
# ==============================================================================

#SBATCH --job-name=afripon_step1
#SBATCH --array=0-448%10
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --output=/path/to/project/afripon_project/logs/step1/extract_%A_%a.log
#SBATCH --error=/path/to/project/afripon_project/logs/step1/extract_%A_%a.err

set -euo pipefail

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------
GATK_HOME=/path/to/project/tools/gatk/gatk-4.2.4.1
_java=$(command -v java 2>/dev/null \
    || find /usr/lib/jvm -name java -type f 2>/dev/null | sort | tail -1 \
    || find /usr -name java -type f 2>/dev/null | sort | tail -1)
[[ -z "$_java" ]] && { echo "ERROR: java not found on $(hostname)"; exit 1; }
export PATH="$(dirname "$_java"):${GATK_HOME}:${PATH}"

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT=/path/to/project/afripon_project
SAMPLE_LIST=${PROJECT}/data/sample_list.txt
VCF_DIR=${PROJECT}/data/bams
OUTPUT_DIR=${PROJECT}/results/per_sample_vcfs
CHROMOSOMES=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 \
             chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 \
             chr20 chr21 chr22)

mkdir -p "$OUTPUT_DIR"

# ---------------------------------------------------------------------------
# Identify this task's sample
# ---------------------------------------------------------------------------
# sample_list.txt: header line + 449 data rows; column 2 = sample alias
SAMPLE=$(tail -n +2 "$SAMPLE_LIST" | cut -d',' -f2 \
         | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p")

[[ -z "$SAMPLE" ]] && { echo "ERROR: no sample for task ${SLURM_ARRAY_TASK_ID}"; exit 1; }

OUTPUT_VCF="${OUTPUT_DIR}/${SAMPLE}.vcf.gz"

# Idempotency guard
if [[ -f "$OUTPUT_VCF" && -f "${OUTPUT_VCF}.tbi" ]]; then
    echo "SKIP: ${SAMPLE} already complete"
    exit 0
fi

echo "START: ${SAMPLE}  (task ${SLURM_ARRAY_TASK_ID})"

# ---------------------------------------------------------------------------
# Per-chromosome extraction — run 4 chromosomes in parallel per batch
# ---------------------------------------------------------------------------
WORKDIR="${OUTPUT_DIR}/.tmp_${SAMPLE}"
mkdir -p "$WORKDIR"
VCF_LIST="${WORKDIR}/vcf_list.txt"
> "$VCF_LIST"

extract_chr() {
    local CHR=$1
    local VCF_IN="${VCF_DIR}/${CHR}.vcf.gz"
    local VCF_OUT="${WORKDIR}/${CHR}.vcf.gz"

    [[ -f "$VCF_IN" ]] || return 0

    gatk SelectVariants \
        -V  "$VCF_IN" \
        -sn "$SAMPLE" \
        -O  "$VCF_OUT" \
        --java-options '-Xmx2g' 2>/dev/null

    [[ -f "$VCF_OUT" ]] && echo "$VCF_OUT" >> "$VCF_LIST"
}
export -f extract_chr
export SAMPLE WORKDIR VCF_DIR VCF_LIST

for (( i = 0; i < ${#CHROMOSOMES[@]}; i += 4 )); do
    for CHR in "${CHROMOSOMES[@]:${i}:4}"; do
        extract_chr "$CHR" &
    done
    wait
done

CHR_COUNT=$(wc -l < "$VCF_LIST")
if [[ "$CHR_COUNT" -eq 0 ]]; then
    echo "ERROR: no chromosome VCFs extracted for ${SAMPLE}"
    rm -rf "$WORKDIR"
    exit 1
fi

# ---------------------------------------------------------------------------
# Merge chromosomes into a single genome-wide per-sample VCF
# ---------------------------------------------------------------------------
echo "MERGE: ${SAMPLE} (${CHR_COUNT}/22 chromosomes)"
gatk MergeVcfs \
    -I  "$VCF_LIST" \
    -O  "$OUTPUT_VCF" \
    --java-options '-Xmx4g' 2>/dev/null

rm -rf "$WORKDIR"

[[ -f "$OUTPUT_VCF" ]] \
    && echo "DONE: ${SAMPLE}" \
    || { echo "ERROR: MergeVcfs failed for ${SAMPLE}"; exit 1; }
