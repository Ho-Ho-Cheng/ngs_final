#!/bin/bash
# 在 login node 執行：從 srr_list.txt 讀取清單，已有 .sra 的跳過，否則執行 prefetch

module load biology
module load SRAToolkit/2.11.1

BASE=/work/u7862780/result/fastq_term
SRA_DIR=${BASE}/sra
LIST=${BASE}/srr_list.txt

echo "===== check_prefetch: $(date '+%Y-%m-%d %H:%M:%S') ====="
echo "SRR list: ${LIST}"
echo ""

while IFS= read -r SRR; do
    [[ "$SRR" =~ ^#.*$ || -z "$SRR" ]] && continue

    SRA_FILE="${SRA_DIR}/${SRR}/${SRR}.sra"

    if [[ -s "$SRA_FILE" ]]; then
        echo "[OK]    ${SRR} — $(du -sh "$SRA_FILE" | cut -f1) — already in sra/"
    else
        echo "[FETCH] ${SRR} — running prefetch..."
        prefetch "$SRR" --max-size 100G --output-directory "$SRA_DIR"
    fi
done < "$LIST"

echo ""
echo "===== 完成: $(date '+%Y-%m-%d %H:%M:%S') ====="
