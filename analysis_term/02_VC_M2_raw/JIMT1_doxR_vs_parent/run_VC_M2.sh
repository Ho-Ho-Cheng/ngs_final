#!/usr/bin/sh
#SBATCH -A ACD114093
#SBATCH -J vc_m2_JIMT1_doxR_vs_parent
#SBATCH -p ngscourse
#SBATCH -c 2
#SBATCH --mem=13g
#SBATCH -o /work/u7862780/result/analysis_term/02_VC_M2_raw/JIMT1_doxR_vs_parent/m2_out.log
#SBATCH -e /work/u7862780/result/analysis_term/02_VC_M2_raw/JIMT1_doxR_vs_parent/m2_err.log
#SBATCH --mail-user=hugo555.ho@gmail.com
#SBATCH --mail-type=FAIL,END

set -euo pipefail
set -v -x

echo "[02_VC_M2_raw] Comparison: JIMT1_doxR_vs_parent"
echo "  normal : JIMT1_parent"
echo "  tumor  : JIMT1_doxR"
echo "Start: $(date '+%Y-%m-%d %H:%M:%S')"

# --- Paths ---
comparison_id=JIMT1_doxR_vs_parent
normal_sample=JIMT1_parent
tumor_sample=JIMT1_doxR
NORMAL_BAM=/work/u7862780/result/analysis_term/01_ALN/JIMT1_parent/JIMT1_parent.sorted.markdup.bam
TUMOR_BAM=/work/u7862780/result/analysis_term/01_ALN/JIMT1_doxR/JIMT1_doxR.sorted.markdup.bam
OUT_DIR=/work/u7862780/result/analysis_term/02_VC_M2_raw/JIMT1_doxR_vs_parent
ref=/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta

cd ${OUT_DIR}

# --- Modules ---
module load biology
module load Python
module load GATK/4.2.0.0

# --- Mutect2 paired calling ---
# -normal must match SM tag set during alignment: SM_JIMT1_parent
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
#   JIMT1_doxR_vs_parent.raw.M2.vcf.gz
#   JIMT1_doxR_vs_parent.raw.M2.vcf.gz.tbi  (auto-created by GATK)
#   JIMT1_doxR_vs_parent.M2.bamout.bam

# --- (Optional) Convert bamout to CRAM to save space ---
# module load SAMTOOLS/1.18
# samtools view -@ 2 -C -T ${ref} \
#     -o ${OUT_DIR}/${comparison_id}.M2.bamout.cram \
#     ${OUT_DIR}/${comparison_id}.M2.bamout.bam
# samtools index -@ 2 ${OUT_DIR}/${comparison_id}.M2.bamout.cram

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S')"
