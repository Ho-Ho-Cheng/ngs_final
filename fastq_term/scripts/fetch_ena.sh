#!/bin/bash
#SBATCH -A ACD114093
#SBATCH -J fetch_fastq
#SBATCH -p ngscourse
#SBATCH -c 2
#SBATCH --mem=13g
#SBATCH --time=12:00:00
#SBATCH -o /work/u7862780/result/fastq_term/logs/fetch_fastq_%j_out.log
#SBATCH -e /work/u7862780/result/fastq_term/logs/fetch_fastq_%j_err.log
#SBATCH --mail-user=hugo555.ho@gmail.com
#SBATCH --mail-type=END,FAIL

# 前置條件：prefetch 必須在 login node 手動執行完畢
#   module load biology && module load SRAToolkit/2.11.1
#   prefetch SRR33139369 SRR33139370 --max-size 100G --output-directory /work/u7862780/result/fastq_term/sra

set -euo pipefail

module load biology
module load SRAToolkit/2.11.1

BASE=/work/u7862780/result/fastq_term
FASTQ_DIR=${BASE}/fastq
SRA_DIR=${BASE}/sra
TMP_DIR=${BASE}/tmp

mkdir -p "$FASTQ_DIR" "$TMP_DIR"

echo "===== Start: $(date '+%Y-%m-%d %H:%M:%S') ====="
fasterq-dump --version || true
echo ""

while IFS= read -r SRR; do
    [[ "$SRR" =~ ^#.*$ || -z "$SRR" ]] && continue

    R1_GZ="${FASTQ_DIR}/${SRR}_1.fastq.gz"
    R2_GZ="${FASTQ_DIR}/${SRR}_2.fastq.gz"
    R1="${FASTQ_DIR}/${SRR}_1.fastq"
    R2="${FASTQ_DIR}/${SRR}_2.fastq"

    echo ""
    echo "===== [RUN] ${SRR}: $(date '+%Y-%m-%d %H:%M:%S') ====="

    if [[ -s "$R1_GZ" && -s "$R2_GZ" ]]; then
        echo "[SKIP] ${SRR} — fastq.gz 已存在，跳過"
        continue
    fi

    FOUND_SRA=$(find "$SRA_DIR" -maxdepth 3 -name "${SRR}.sra" | head -n 1 || true)

    if [[ -z "$FOUND_SRA" || ! -s "$FOUND_SRA" ]]; then
        echo "[ERROR] 找不到 ${SRR}.sra，請先在 login node 執行 check_prefetch.sh"
        exit 3
    fi

    echo "[INFO] 找到 SRA: $FOUND_SRA"
    echo "[INFO] fasterq-dump ${SRR}"

    fasterq-dump "$FOUND_SRA" \
        --split-files \
        --outdir "$FASTQ_DIR" \
        --threads 2 \
        --temp "$TMP_DIR"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "[ERROR] fasterq-dump 後找不到 paired FASTQ: $R1 / $R2"
        exit 4
    fi

    echo "[INFO] gzip FASTQ"
    gzip -f "$R1"
    gzip -f "$R2"

    echo "[DONE] ${SRR}: $(date '+%Y-%m-%d %H:%M:%S')"
    ls -lh "$R1_GZ" "$R2_GZ"
done < "${BASE}/srr_list.txt"

echo ""
echo "===== 全部完成: $(date '+%Y-%m-%d %H:%M:%S') ====="
ls -lh "$FASTQ_DIR"/*.fastq.gz 2>/dev/null || true
