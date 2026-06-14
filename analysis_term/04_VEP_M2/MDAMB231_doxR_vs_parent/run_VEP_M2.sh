#!/usr/bin/sh
#SBATCH -A ACD114093
#SBATCH -J vep_m2_MDAMB231_doxR_vs_parent
#SBATCH -p ngscourse
#SBATCH -c 2
#SBATCH --mem=13g
#SBATCH -o /work/u7862780/result/analysis_term/04_VEP_M2/MDAMB231_doxR_vs_parent/vep_out.log
#SBATCH -e /work/u7862780/result/analysis_term/04_VEP_M2/MDAMB231_doxR_vs_parent/vep_err.log
#SBATCH --mail-user=hugo555.ho@gmail.com
#SBATCH --mail-type=FAIL,END

set -euo pipefail
set -v -x

echo "[04_VEP_M2] Comparison: MDAMB231_doxR_vs_parent"
echo "Start: $(date '+%Y-%m-%d %H:%M:%S')"

# --- Paths ---
comparison_id=MDAMB231_doxR_vs_parent
INPUT_VCF=/work/u7862780/result/analysis_term/03_FilterMutectCalls/MDAMB231_doxR_vs_parent/MDAMB231_doxR_vs_parent.filtered.M2.vcf.gz
OUT_DIR=/work/u7862780/result/analysis_term/04_VEP_M2/MDAMB231_doxR_vs_parent

VEP_PATH=/opt/ohpc/Taiwania3/pkg/biology/Ensembl-VEP/ensembl-vep/vep
VEP_CACHE_DIR=/opt/ohpc/Taiwania3/pkg/biology/DATABASE/VEP/Cache
VEP_FASTA=/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta
BCFTOOLS=/opt/ohpc/Taiwania3/pkg/biology/BCFtools/bcftools_v1.13/bin/bcftools

cd ${OUT_DIR}

# --- Modules (from vep_M2.sh) ---
module load biology
module load Perl/5.28.1
module load old-module pkg/Anaconda3
export PATH=${PATH}:/opt/ohpc/Taiwania3/pkg/biology/HTSLIB/htslib_v1.13/bin:/opt/ohpc/Taiwania3/pkg/biology/SAMTOOLS/samtools_v1.15.1/bin

# --- bcftools norm: split multiallelic sites ---
echo "bcftools norm: Start $(date '+%Y-%m-%d %H:%M:%S')"
${BCFTOOLS} norm -m -any ${INPUT_VCF} \
    -Oz \
    -o ${OUT_DIR}/${comparison_id}.normed.M2.vcf.gz
${BCFTOOLS} index -t -f ${OUT_DIR}/${comparison_id}.normed.M2.vcf.gz
echo "bcftools norm: Done $(date '+%Y-%m-%d %H:%M:%S')"
# Output: MDAMB231_doxR_vs_parent.normed.M2.vcf.gz[.tbi]

# --- VEP annotation ---
echo "VEP: Start $(date '+%Y-%m-%d %H:%M:%S')"
${VEP_PATH} --cache --offline \
    --cache_version 108 \
    --dir_cache ${VEP_CACHE_DIR} \
    --assembly GRCh38 \
    --fasta ${VEP_FASTA} \
    --fork 2 \
    -i ${OUT_DIR}/${comparison_id}.normed.M2.vcf.gz \
    --check_existing \
    --af_gnomade \
    --af_gnomadg \
    --hgvs \
    --sift b \
    --polyphen b \
    --symbol \
    --vcf \
    -o ${OUT_DIR}/${comparison_id}.vep.vcf \
    --force_overwrite
echo "VEP: Done $(date '+%Y-%m-%d %H:%M:%S')"
# Output: MDAMB231_doxR_vs_parent.vep.vcf

# --- Generate full TSV (all VEP fields; Step 05 Python will select columns) ---
echo "TSV generation: Start $(date '+%Y-%m-%d %H:%M:%S')"
echo -e "CHROM\tPOS\tREF\tALT\tFILTER\tDP\t$(${BCFTOOLS} +split-vep -l ${OUT_DIR}/${comparison_id}.vep.vcf | cut -f 2 | tr '\n' '\t' | sed 's/\t$//')" \
    > ${OUT_DIR}/${comparison_id}.vep.tsv
${BCFTOOLS} +split-vep \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%DP\t%CSQ\n' \
    -A tab \
    ${OUT_DIR}/${comparison_id}.vep.vcf \
    >> ${OUT_DIR}/${comparison_id}.vep.tsv
echo "TSV generation: Done $(date '+%Y-%m-%d %H:%M:%S')"
# Output: MDAMB231_doxR_vs_parent.vep.tsv
# Fields include: Gene, SYMBOL, Consequence, IMPACT, HGVSc, HGVSp,
#   Existing_variation, SIFT, PolyPhen, gnomADe_AF, gnomADg_AF, and more.

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S')"
