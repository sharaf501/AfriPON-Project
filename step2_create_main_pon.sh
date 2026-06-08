#!/bin/bash
# ==============================================================================
# AfriPON — Step 2: Create all-samples recurrent-site PON
# ==============================================================================
#
# Purpose:
#   Build a genome-wide PON-like recurrent site panel from all 449 African
#   normal blood samples. A site is included if it has a non-reference genotype
#   in at least MIN_SAMPLE_COUNT samples.
#
# Workflow:
#   1. Build sample map of all per-sample VCFs.
#   2. Extract non-reference genotypes per sample.
#   3. Keep sites seen in >= MIN_SAMPLE_COUNT samples.
#   4. Emit sorted bgzipped VCF with NS (number of supporting samples).
#
# Input:
#   results/per_sample_vcfs/     — Per-sample VCFs from Step 1
#   data/reference/              — Reference genome (for VCF sort order)
#
# Output:
#   results/main_pon/AfriPON_n449.vcf.gz(.tbi)
#
# SLURM:
#   Single job, 8 CPUs, 64 GB, 72 h walltime.
#   To submit: sbatch step2_create_main_pon.sh
# ==============================================================================

#SBATCH --job-name=afripon_step2
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=72:00:00
#SBATCH --output=/path/to/project/afripon_project/logs/step2/create_main_pon_%j.log
#SBATCH --error=/path/to/project/afripon_project/logs/step2/create_main_pon_%j.err

set -euo pipefail

# ---------------------------------------------------------------------------
# Environment — restore a sane PATH (SLURM may strip /usr/bin and /bin)
# ---------------------------------------------------------------------------
export PATH=/usr/bin:/bin:/usr/local/bin:$PATH
GATK_HOME=/path/to/project/tools/gatk/gatk-4.2.4.1

# Resolve Java dynamically because JVM install paths can differ by node
JAVA_BIN=""
if [[ -x /usr/bin/java ]]; then
    JAVA_BIN=/usr/bin/java
elif command -v java >/dev/null 2>&1; then
    JAVA_BIN="$(command -v java)"
else
    JAVA_BIN="$(find /usr/lib/jvm -type f -name java 2>/dev/null | head -1 || true)"
fi

[[ -n "$JAVA_BIN" && -x "$JAVA_BIN" ]] || { echo "ERROR: java not found on this node"; exit 1; }

export JAVA_HOME="$(dirname "$(dirname "$JAVA_BIN")")"
export PATH="$(dirname "$JAVA_BIN"):${GATK_HOME}:${PATH}"

echo "Using java from PATH"
echo "GATK: $(gatk --version 2>/dev/null | head -1)"
# Paths
# ---------------------------------------------------------------------------
PROJECT=/path/to/project/afripon_project
REFERENCE=${PROJECT}/data/reference/Homo_sapiens_assembly38.fasta
VCF_DIR=${PROJECT}/results/per_sample_vcfs
OUTPUT_DIR=${PROJECT}/results/main_pon
SAMPLE_MAP=${OUTPUT_DIR}/sample_map.tsv
OUTPUT_VCF=${OUTPUT_DIR}/AfriPON_n449.vcf.gz
THREADS=${SLURM_CPUS_PER_TASK:-8}
MIN_SAMPLE_COUNT=${MIN_SAMPLE_COUNT:-2}

REF_DICT=${REFERENCE%.fasta}.dict
[[ -f "$REF_DICT" ]] || REF_DICT=${REFERENCE%.fa}.dict

# Scratch: prefer SLURM-managed node-local storage, fall back to GPFS
SCRATCH=${SLURM_TMPDIR:-${OUTPUT_DIR}/.scratch_${SLURM_JOB_ID:-$$}}
mkdir -p "$OUTPUT_DIR" "$SCRATCH"

# ---------------------------------------------------------------------------
# Validate inputs
# ---------------------------------------------------------------------------
[[ -f "$REFERENCE" ]] || { echo "ERROR: reference not found: $REFERENCE"; exit 1; }
[[ -f "$REF_DICT" ]]  || { echo "ERROR: reference dictionary not found: $REF_DICT"; exit 1; }

# ---------------------------------------------------------------------------
# Build sample map
# ---------------------------------------------------------------------------
echo "Building sample map..."
find "$VCF_DIR" -maxdepth 1 -type f -name "*.vcf.gz" | sort | while read -r vcf; do
    sample=$(basename "$vcf" .vcf.gz)
    printf '%s\t%s\n' "$sample" "$vcf"
done > "$SAMPLE_MAP"

SAMPLE_COUNT=$(wc -l < "$SAMPLE_MAP")
[[ "$SAMPLE_COUNT" -eq 0 ]] && { echo "ERROR: sample map is empty"; exit 1; }
echo "Samples: ${SAMPLE_COUNT}"

# Check all VCF indexes exist
echo "Checking VCF indexes..."
MISSING=0
while IFS=$'\t' read -r sample vcf; do
    if [[ ! -f "${vcf}.tbi" && ! -f "${vcf}.csi" ]]; then
        echo "  MISSING INDEX: $vcf"
        (( MISSING++ ))
    fi
done < "$SAMPLE_MAP"
[[ "$MISSING" -gt 0 ]] && { echo "ERROR: ${MISSING} VCF(s) missing index"; exit 1; }

# ---------------------------------------------------------------------------
# Build recurrent-site panel from non-reference genotype support
# ---------------------------------------------------------------------------
echo "START: recurrent-site aggregation (min samples: ${MIN_SAMPLE_COUNT})..."

SITE_SAMPLE_TSV=${SCRATCH}/site_sample.tsv
SITE_SAMPLE_UNIQ=${SCRATCH}/site_sample.uniq.tsv
PON_BODY=${SCRATCH}/pon_body.vcf
PON_HEADER=${SCRATCH}/pon_header.vcf
PON_RAW=${SCRATCH}/pon_raw.vcf

rm -f "$OUTPUT_VCF" "${OUTPUT_VCF}.tbi" "$SITE_SAMPLE_TSV" "$SITE_SAMPLE_UNIQ" "$PON_BODY" "$PON_HEADER" "$PON_RAW"

while IFS=$'\t' read -r sample vcf; do
    zcat "$vcf" \
        | awk -v s="$sample" 'BEGIN{FS="\t"; OFS="\t"} !/^#/ {split($10,a,":"); gt=a[1]; if(gt!="0/0" && gt!="0|0" && gt!="./." && gt!=".") print $1,$2,$4,$5,s}' \
        >> "$SITE_SAMPLE_TSV"
done < "$SAMPLE_MAP"

[[ -s "$SITE_SAMPLE_TSV" ]] || { echo "ERROR: no non-reference records extracted"; exit 1; }

sort --parallel="$THREADS" -S 12G -T "$SCRATCH" -k1,1 -k2,2n -k3,3 -k4,4 -k5,5 "$SITE_SAMPLE_TSV" | uniq > "$SITE_SAMPLE_UNIQ"

awk -v min="$MIN_SAMPLE_COUNT" 'BEGIN{FS=OFS="\t"}
    {
        key=$1 FS $2 FS $3 FS $4
        if (NR==1) { prev=key; cnt=1; next }
        if (key==prev) { cnt++ }
        else {
            if (cnt>=min) {
                split(prev,a,FS)
                print a[1],a[2],".",a[3],a[4],".","PASS","NS="cnt
            }
            prev=key
            cnt=1
        }
    }
    END {
        if (NR>0 && cnt>=min) {
            split(prev,a,FS)
            print a[1],a[2],".",a[3],a[4],".","PASS","NS="cnt
        }
    }' "$SITE_SAMPLE_UNIQ" > "$PON_BODY"

echo "##fileformat=VCFv4.2" > "$PON_HEADER"
echo "##source=AfriPON_recurrent_site_builder" >> "$PON_HEADER"
echo "##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with non-reference genotype at this site\">" >> "$PON_HEADER"
awk '/^@SQ/ {sn=""; ln=""; for(i=1;i<=NF;i++){if($i ~ /^SN:/) sn=substr($i,4); if($i ~ /^LN:/) ln=substr($i,4)} if(sn!="") print "##contig=<ID=" sn ",length=" ln ">"}' "$REF_DICT" >> "$PON_HEADER"
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' >> "$PON_HEADER"

cat "$PON_HEADER" "$PON_BODY" > "$PON_RAW"

env JAVA_HOME="$JAVA_HOME" gatk SortVcf \
    -I "$PON_RAW" \
    -O "$OUTPUT_VCF" \
    -SD "$REF_DICT" \
    --CREATE_INDEX true \
    --java-options '-Xmx24g'

[[ -f "$OUTPUT_VCF" ]] || { echo "ERROR: failed to create ${OUTPUT_VCF}"; exit 1; }

VARIANT_COUNT=$(zcat "$OUTPUT_VCF" | grep -vc '^#')
echo "DONE: ${OUTPUT_VCF}"
echo "  Variants: ${VARIANT_COUNT}  |  Size: $(ls -lh "$OUTPUT_VCF" | awk '{print $5}')"

rm -f "$SAMPLE_MAP"
rm -rf "$SCRATCH"
echo "=== AfriPON Step 2 complete ==="
