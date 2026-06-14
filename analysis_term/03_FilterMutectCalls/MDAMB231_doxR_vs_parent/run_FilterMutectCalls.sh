#!/usr/bin/sh
#SBATCH -A ACD114093
#SBATCH -J filter_m2_MDAMB231_doxR_vs_parent
#SBATCH -p ngscourse
#SBATCH -c 2
#SBATCH --mem=13g
#SBATCH -o /work/u7862780/result/analysis_term/03_FilterMutectCalls/MDAMB231_doxR_vs_parent/filter_m2_out.log
#SBATCH -e /work/u7862780/result/analysis_term/03_FilterMutectCalls/MDAMB231_doxR_vs_parent/filter_m2_err.log
#SBATCH --mail-user=hugo555.ho@gmail.com
#SBATCH --mail-type=FAIL,END

set -euo pipefail
set -v -x

echo "[03_FilterMutectCalls] Comparison: MDAMB231_doxR_vs_parent"
echo "Start: $(date '+%Y-%m-%d %H:%M:%S')"

# --- Paths ---
comparison_id=MDAMB231_doxR_vs_parent
INPUT_VCF=/work/u7862780/result/analysis_term/02_VC_M2_raw/MDAMB231_doxR_vs_parent/MDAMB231_doxR_vs_parent.raw.M2.vcf.gz
OUT_DIR=/work/u7862780/result/analysis_term/03_FilterMutectCalls/MDAMB231_doxR_vs_parent
ref=/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta

cd ${OUT_DIR}

# --- Modules ---
module load biology
module load Python
module load GATK/4.2.0.0
module load bcftools

# --- FilterMutectCalls ---
# Produces filtered VCF with FILTER annotations; retains PASS and non-PASS variants.
echo "FilterMutectCalls: Start $(date '+%Y-%m-%d %H:%M:%S')"
gatk FilterMutectCalls \
    -R ${ref} \
    -V ${INPUT_VCF} \
    -O ${OUT_DIR}/${comparison_id}.filtered.M2.vcf.gz
echo "FilterMutectCalls: Done $(date '+%Y-%m-%d %H:%M:%S')"
# Expected outputs:
#   MDAMB231_doxR_vs_parent.filtered.M2.vcf.gz
#   MDAMB231_doxR_vs_parent.filtered.M2.vcf.gz.tbi  (auto-created by GATK)

# --- (Optional) PASS-only subset ---
# Convenience file only; downstream steps should use filtered.M2.vcf.gz as primary input.
echo "bcftools PASS-only: Start $(date '+%Y-%m-%d %H:%M:%S')"
bcftools view -f PASS \
    -O z \
    -o ${OUT_DIR}/${comparison_id}.pass_only.M2.vcf.gz \
    ${OUT_DIR}/${comparison_id}.filtered.M2.vcf.gz
bcftools index --tbi ${OUT_DIR}/${comparison_id}.pass_only.M2.vcf.gz
echo "bcftools PASS-only: Done $(date '+%Y-%m-%d %H:%M:%S')"
# Expected outputs:
#   MDAMB231_doxR_vs_parent.pass_only.M2.vcf.gz
#   MDAMB231_doxR_vs_parent.pass_only.M2.vcf.gz.tbi

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S')"
