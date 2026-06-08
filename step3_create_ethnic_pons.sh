#!/bin/bash
# ==============================================================================
# AfriPON — Step 3: Create ethnic-group-specific recurrent-site PONs
# ==============================================================================
#
# Purpose:
#   Build a separate recurrent-site panel for each ethnolinguistic group that
#   has at least 5 normal samples. A site is included if it has a non-reference
#   genotype in at least MIN_SAMPLE_COUNT samples of that group.
#
# Ethnic groups processed (n ≥ 5, derived at runtime from sample_list.txt):
#   ATYAP(14)  BAJJU(5)   BINI(11)   BOKI(5)    BOLE(7)    BURA-PABIR(13)
#   EBIRA(8)   EFIK(9)    ESAN(5)    FULANI(33) HAM(11)    HAUSA(27)
#   IBIBIO(26) IGALA(8)   IGBO(32)   IKWERRE(6) IZON(10)   JUKUN(5)
#   KANURI(19) MWAHAVUL(7) NGAS(5)   NUPE(10)   TANGALE(45) TERA(20)
#   TULA(8)    URHOBO(5)  WAJA(10)   YORUBA(26)  → 28 groups total
#
# Input:
#   results/per_sample_vcfs/   — Per-sample VCFs from Step 1
#   data/sample_list.txt       — Col 2 = sample alias, Col 7 = ethnic group
#   data/reference/            — Reference genome (for VCF sort order)
#
# Output (per group):
#   results/ethnic_pons/AfriPON_{GROUP}_n{N}.vcf.gz(.tbi)
#
# SLURM:
#   Array job: 1 task per ethnic group (28 total), 3 concurrent, 48 h per task.
#   To submit: sbatch step3_create_ethnic_pons.sh
#   To rerun specific groups: sbatch --array=<ids> step3_create_ethnic_pons.sh
#
# Note:
#   The script is idempotent — a group is skipped if its PON VCF already exists.
# ==============================================================================

#SBATCH --job-name=afripon_step3
#SBATCH --array=1-28%3
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=/afripon_project/logs/step3/ethnic_pon_%A_%a.log
#SBATCH --error=/afripon_project/logs/step3/ethnic_pon_%A_%a.err

set -euo pipefail

# ---------------------------------------------------------------------------
# Environment — restore a sane PATH (SLURM may strip /usr/bin and /bin)
# ---------------------------------------------------------------------------
export PATH=/usr/bin:/bin:/usr/local/bin:$PATH
GATK_HOME=/tools/gatk/gatk-4.2.4.1

# Resolve Java dynamically because JVM install paths can differ by node
JAVA_BIN=""
for candidate in \
    /usr/bin/java \
    /etc/alternatives/java \
    /usr/java/latest/bin/java \
    /usr/lib/jvm/*/bin/java \
    /usr/lib/jvm/*/jre/bin/java \
    /opt/*/bin/java \
    "$(command -v java 2>/dev/null || true)"
do
    [[ -n "$candidate" ]] || continue
    if [[ -x "$candidate" ]]; then
        JAVA_BIN="$(readlink -f "$candidate" 2>/dev/null || echo "$candidate")"
        break
    fi
done

if [[ -z "$JAVA_BIN" ]]; then
    JAVA_BIN="$(find /usr/lib/jvm /usr/java /opt -type f -name java 2>/dev/null | head -1 || true)"
fi

[[ -n "$JAVA_BIN" && -x "$JAVA_BIN" ]] || { echo "ERROR: java not found on this node"; exit 1; }

export JAVA_HOME="$(dirname "$(dirname "$JAVA_BIN")")"
export PATH="$(dirname "$JAVA_BIN"):${GATK_HOME}:${PATH}"

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT=/afripon_project
REFERENCE=${PROJECT}/data/reference/Homo_sapiens_assembly38.fasta
SAMPLE_LIST=${PROJECT}/data/sample_list.txt
VCF_DIR=${PROJECT}/results/per_sample_vcfs
OUTPUT_DIR=${PROJECT}/results/ethnic_pons
THREADS=${SLURM_CPUS_PER_TASK:-8}
MIN_SAMPLE_COUNT=${MIN_SAMPLE_COUNT:-2}

REF_DICT=${REFERENCE%.fasta}.dict
[[ -f "$REF_DICT" ]] || REF_DICT=${REFERENCE%.fa}.dict

[[ -f "$REFERENCE" ]] || { echo "ERROR: reference not found: $REFERENCE"; exit 1; }
[[ -f "$REF_DICT" ]]  || { echo "ERROR: reference dictionary not found: $REF_DICT"; exit 1; }
[[ -f "$SAMPLE_LIST" ]] || { echo "ERROR: sample list not found: $SAMPLE_LIST"; exit 1; }

# Scratch: prefer SLURM-managed node-local storage, fall back to GPFS
SCRATCH=${SLURM_TMPDIR:-${OUTPUT_DIR}/.scratch}
mkdir -p "$OUTPUT_DIR" "$SCRATCH"

# ---------------------------------------------------------------------------
# Build ordered list of ethnic groups with ≥ 5 samples (deterministic sort)
# ---------------------------------------------------------------------------
mapfile -t ETHNIC_GROUPS < <(
    tail -n +2 "$SAMPLE_LIST" \
    | cut -d',' -f7 \
    | grep -v '^$' \
    | grep -v 'UNCERTAIN' \
    | sort \
    | uniq -c \
    | awk '$1 >= 5 {print $2}' \
    | sort
)

TOTAL=${#ETHNIC_GROUPS[@]}
if [[ $SLURM_ARRAY_TASK_ID -lt 1 || $SLURM_ARRAY_TASK_ID -gt $TOTAL ]]; then
    echo "ERROR: task ID ${SLURM_ARRAY_TASK_ID} out of range (1–${TOTAL})"
    exit 1
fi

ETHNIC_GROUP="${ETHNIC_GROUPS[$((SLURM_ARRAY_TASK_ID - 1))]}"

echo "======================================================="
echo "AfriPON Step 3 — ethnic group: ${ETHNIC_GROUP}"
echo "Task: ${SLURM_ARRAY_TASK_ID} / ${TOTAL}  |  Node: $(hostname)"
echo "======================================================="

# ---------------------------------------------------------------------------
# Idempotency: skip if PON already exists
# ---------------------------------------------------------------------------
# We don't know N yet, so glob-match to check for any existing VCF
existing=$(ls "${OUTPUT_DIR}/AfriPON_${ETHNIC_GROUP}_n"*.vcf.gz 2>/dev/null | head -1 || true)
if [[ -n "$existing" ]]; then
    echo "SKIP: ${existing} already exists"
    exit 0
fi

# ---------------------------------------------------------------------------
# Build sample map for this ethnic group
# ---------------------------------------------------------------------------
SAMPLE_MAP="${OUTPUT_DIR}/sample_map_${ETHNIC_GROUP}.tsv"
trap 'rm -f "$SAMPLE_MAP"' EXIT
tail -n +2 "$SAMPLE_LIST" \
| awk -F',' -v group="$ETHNIC_GROUP" -v vcf_dir="$VCF_DIR" \
    '$7 == group { printf "%s\t%s/%s.vcf.gz\n", $2, vcf_dir, $2 }' \
> "$SAMPLE_MAP"

[[ -s "$SAMPLE_MAP" ]] \
    || { echo "ERROR: no samples found for ${ETHNIC_GROUP}"; exit 1; }

SAMPLE_COUNT=$(wc -l < "$SAMPLE_MAP")
echo "Samples: ${SAMPLE_COUNT}"

# Verify all VCF files and indexes exist
MISSING=0
while IFS=$'\t' read -r sample vcf; do
    if [[ ! -f "$vcf" ]]; then
        echo "  MISSING VCF: $vcf"
        (( MISSING++ ))
    elif [[ ! -f "${vcf}.tbi" && ! -f "${vcf}.csi" ]]; then
        echo "  MISSING INDEX: $vcf"
        (( MISSING++ ))
    fi
done < "$SAMPLE_MAP"
[[ "$MISSING" -gt 0 ]] && { echo "ERROR: ${MISSING} VCF(s)/index(es) missing"; exit 1; }

# ---------------------------------------------------------------------------
# Build recurrent-site panel from non-reference genotype support
# ---------------------------------------------------------------------------
OUTPUT_VCF="${OUTPUT_DIR}/AfriPON_${ETHNIC_GROUP}_n${SAMPLE_COUNT}.vcf.gz"
SITE_SAMPLE_TSV=${SCRATCH}/site_sample_${ETHNIC_GROUP}.tsv
SITE_SAMPLE_UNIQ=${SCRATCH}/site_sample_${ETHNIC_GROUP}.uniq.tsv
PON_BODY=${SCRATCH}/pon_body_${ETHNIC_GROUP}.vcf
PON_HEADER=${SCRATCH}/pon_header_${ETHNIC_GROUP}.vcf
PON_RAW=${SCRATCH}/pon_raw_${ETHNIC_GROUP}.vcf

rm -f "$OUTPUT_VCF" "${OUTPUT_VCF}.tbi" "$SITE_SAMPLE_TSV" "$SITE_SAMPLE_UNIQ" "$PON_BODY" "$PON_HEADER" "$PON_RAW"

echo "START: recurrent-site aggregation (min samples: ${MIN_SAMPLE_COUNT})..."
while IFS=$'\t' read -r sample vcf; do
    zcat "$vcf" \
        | awk -v s="$sample" 'BEGIN{FS="\t"; OFS="\t"} !/^#/ {split($10,a,":"); gt=a[1]; if(gt!="0/0" && gt!="0|0" && gt!="./." && gt!=".") print $1,$2,$4,$5,s}' \
        >> "$SITE_SAMPLE_TSV"
done < "$SAMPLE_MAP"

[[ -s "$SITE_SAMPLE_TSV" ]] || { echo "ERROR: no non-reference records extracted for ${ETHNIC_GROUP}"; exit 1; }

sort --parallel="$THREADS" -S 8G -T "$SCRATCH" -k1,1 -k2,2n -k3,3 -k4,4 -k5,5 "$SITE_SAMPLE_TSV" | uniq > "$SITE_SAMPLE_UNIQ"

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

# ---------------------------------------------------------------------------
# Write VCF
# ---------------------------------------------------------------------------
echo "##fileformat=VCFv4.2" > "$PON_HEADER"
echo "##source=AfriPON_recurrent_site_builder" >> "$PON_HEADER"
echo "##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with non-reference genotype at this site\">" >> "$PON_HEADER"
awk '/^@SQ/ {sn=""; ln=""; for(i=1;i<=NF;i++){if($i ~ /^SN:/) sn=substr($i,4); if($i ~ /^LN:/) ln=substr($i,4)} if(sn!="") print "##contig=<ID=" sn ",length=" ln ">"}' "$REF_DICT" >> "$PON_HEADER"
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' >> "$PON_HEADER"

cat "$PON_HEADER" "$PON_BODY" > "$PON_RAW"

env JAVA_HOME="$JAVA_HOME" gatk SortVcf \
    -I "$PON_RAW" \
    -O  "$OUTPUT_VCF" \
    -SD "$REF_DICT" \
    --CREATE_INDEX true \
    --java-options '-Xmx24g'

[[ -f "$OUTPUT_VCF" ]] || { echo "ERROR: failed to create ${OUTPUT_VCF}"; exit 1; }

VARIANT_COUNT=$(zcat "$OUTPUT_VCF" | grep -vc '^#')
echo "DONE: ${OUTPUT_VCF}"
echo "  Variants: ${VARIANT_COUNT}  |  Size: $(ls -lh "$OUTPUT_VCF" | awk '{print $5}')"

rm -f "$SITE_SAMPLE_TSV" "$SITE_SAMPLE_UNIQ" "$PON_BODY" "$PON_HEADER" "$PON_RAW"
rm -rf "${SCRATCH}/tmp_${ETHNIC_GROUP}_"* 2>/dev/null || true
echo "=== Step 3 complete: ${ETHNIC_GROUP} ==="
