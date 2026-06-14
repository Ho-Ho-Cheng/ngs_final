#!/usr/bin/sh
#SBATCH -A ACD114093
#SBATCH -J aln_MDAMB231_parent
#SBATCH -p ngscourse
#SBATCH -c 2
#SBATCH --mem=13g
#SBATCH -o /work/u7862780/result/analysis_term/01_ALN/MDAMB231_parent/al_out.log
#SBATCH -e /work/u7862780/result/analysis_term/01_ALN/MDAMB231_parent/al_err.log
#SBATCH --mail-user=hugo555.ho@gmail.com
#SBATCH --mail-type=FAIL,END

set -euo pipefail
set -v -x

echo "[01_ALN] Sample: MDAMB231_parent"
echo "Start: $(date '+%Y-%m-%d %H:%M:%S')"

# --- Paths ---
sample_id=MDAMB231_parent
srr=SRR33139370
R1=/work/u7862780/result/fastq_term/fastq/SRR33139370_1.fastq.gz
R2=/work/u7862780/result/fastq_term/fastq/SRR33139370_2.fastq.gz
OUT_DIR=/work/u7862780/result/analysis_term/01_ALN/MDAMB231_parent
ref=/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta
PICARD=/work/opt/ohpc/Taiwania3/pkg/biology/Picard/picard_v2.27.4/share/picard-2.27.4-0/picard.jar

cd ${OUT_DIR}

# --- Modules ---
module load biology
module load BWA/0.7.17
module load SAMTOOLS/1.18

# --- BWA-MEM alignment ---
echo "BWA-MEM: Start $(date '+%Y-%m-%d %H:%M:%S')"
bwa mem -M \
    -R "@RG\tID:GP_${sample_id}\tSM:SM_${sample_id}\tPL:ILLUMINA" \
    -t 40 -K 1000000 \
    ${ref} ${R1} ${R2} \
    > ${OUT_DIR}/${sample_id}.sam
echo "BWA-MEM: Done $(date '+%Y-%m-%d %H:%M:%S')"

# --- SAM -> BAM ---
echo "samtools view: Start $(date '+%Y-%m-%d %H:%M:%S')"
samtools view -@ 2 -S -b ${OUT_DIR}/${sample_id}.sam > ${OUT_DIR}/${sample_id}.bam
echo "samtools view: Done $(date '+%Y-%m-%d %H:%M:%S')"

# --- Sort ---
echo "samtools sort: Start $(date '+%Y-%m-%d %H:%M:%S')"
samtools sort -@ 2 ${OUT_DIR}/${sample_id}.bam -o ${OUT_DIR}/${sample_id}.sorted.bam
echo "samtools sort: Done $(date '+%Y-%m-%d %H:%M:%S')"

# --- Index sorted BAM ---
echo "samtools index: Start $(date '+%Y-%m-%d %H:%M:%S')"
samtools index -@ 2 ${OUT_DIR}/${sample_id}.sorted.bam
echo "samtools index: Done $(date '+%Y-%m-%d %H:%M:%S')"

# --- Picard MarkDuplicates ---
echo "MarkDuplicates: Start $(date '+%Y-%m-%d %H:%M:%S')"
java -jar ${PICARD} MarkDuplicates \
    -I ${OUT_DIR}/${sample_id}.sorted.bam \
    -O ${OUT_DIR}/${sample_id}.sorted.markdup.bam \
    -M ${OUT_DIR}/${sample_id}_markdup_metrics.txt \
    --CREATE_INDEX true
echo "MarkDuplicates: Done $(date '+%Y-%m-%d %H:%M:%S')"

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S')"
