#!/usr/bin/sh
#SBATCH -A ACD114093
#SBATCH -J vc_m2_MDAMB231_doxR_vs_parent
#SBATCH -p ngscourse
#SBATCH -c 2
#SBATCH --mem=13g
#SBATCH -o /work/u7862780/result/analysis_term/02_VC_M2_raw/MDAMB231_doxR_vs_parent/m2_out.log
#SBATCH -e /work/u7862780/result/analysis_term/02_VC_M2_raw/MDAMB231_doxR_vs_parent/m2_err.log
#SBATCH --mail-user=hugo555.ho@gmail.com
#SBATCH --mail-type=FAIL,END

set -euo pipefail
set -v -x

echo "[02_VC_M2_raw] Comparison: MDAMB231_doxR_vs_parent"
echo "  normal : MDAMB231_parent"
echo "  tumor  : MDAMB231_doxR"
echo "Start: $(date '+%Y-%m-%d %H:%M:%S')"

# --- Paths ---
comparison_id=MDAMB231_doxR_vs_parent
normal_sample=MDAMB231_parent
tumor_sample=MDAMB231_doxR
NORMAL_BAM=/work/u7862780/result/analysis_term/01_ALN/MDAMB231_parent/MDAMB231_parent.sorted.markdup.bam
TUMOR_BAM=/work/u7862780/result/analysis_term/01_ALN/MDAMB231_doxR/MDAMB231_doxR.sorted.markdup.bam
OUT_DIR=/work/u7862780/result/analysis_term/02_VC_M2_raw/MDAMB231_doxR_vs_parent
ref=/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta

cd ${OUT_DIR}

# --- Modules ---
module load biology
module load Python
module load GATK/4.2.0.0

# --- Mutect2 paired calling ---
# -normal must match SM tag set during alignment: SM_MDAMB231_parent
echo "Mutect2: Start $(date '+%Y-%m-%d %H:%M:%S')"
gatk Mutect2 \
    -R ${ref} \
    -I ${NORMAL_BAM} \
    -I ${TUMOR_BAM} \
    -normal SM_${normal_sample} \
    -O ${OUT_DIR}/${comparison_id}.raw.M2.vcf.gz \
    --bam-output ${OUT_DIR}/${comparison_id}.M2.bamout.bam \
    -L chr1 -L chr2 -L chr3 -L chr4 -L chr5 -L chr6 -L chr7 -L chr8 -L chr9 \
    -L chr10 -L chr11 -L chr12 -L chr13 -L chr14 -L chr15 -L chr16 -L chr17 \
    -L chr18 -L chr19 -L chr20 -L chr21 -L chr22
echo "Mutect2: Done $(date '+%Y-%m-%d %H:%M:%S')"
# Expected outputs:
#   MDAMB231_doxR_vs_parent.raw.M2.vcf.gz
#   MDAMB231_doxR_vs_parent.raw.M2.vcf.gz.tbi  (auto-created by GATK)
#   MDAMB231_doxR_vs_parent.M2.bamout.bam

# --- (Optional) Convert bamout to CRAM to save space ---
# module load SAMTOOLS/1.18
# samtools view -@ 2 -C -T ${ref} \
#     -o ${OUT_DIR}/${comparison_id}.M2.bamout.cram \
#     ${OUT_DIR}/${comparison_id}.M2.bamout.bam
# samtools index -@ 2 ${OUT_DIR}/${comparison_id}.M2.bamout.cram

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S')"
