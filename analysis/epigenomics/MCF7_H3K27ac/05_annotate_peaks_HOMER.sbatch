#!/bin/bash
#SBATCH -J H3K27ac_annotHOMER
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -o slurm_annotHOMER_%j.out
#SBATCH -e slurm_annotHOMER_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

module load homer 2>/dev/null || true

if ! command -v annotatePeaks.pl >/dev/null 2>&1; then
  echo "[ERROR] annotatePeaks.pl not found. Load HOMER module or add HOMER to PATH."
  exit 1
fi

GAIN="downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed"
LOSS="downstream/H3K27ac_LOSS_in_Tegto_padj0.05_lfc1.bed"
OUT="downstream/annotation_homer"
mkdir -p "${OUT}"

# HOMER expects: chr start end [optional name]
# Your BED is: chr start end peak_id score strand (fine)

annotatePeaks.pl "${GAIN}" hg38 > "${OUT}/GAIN_in_Tegto.annotatePeaks.txt"
annotatePeaks.pl "${LOSS}" hg38 > "${OUT}/LOSS_in_Tegto.annotatePeaks.txt"

# Make compact CSVs with promoter flag (|Distance to TSS| <= 2000)
# Column names include "Distance to TSS" in HOMER output header.
for f in "${OUT}/GAIN_in_Tegto.annotatePeaks.txt" "${OUT}/LOSS_in_Tegto.annotatePeaks.txt"; do
  base=$(basename "$f" .annotatePeaks.txt)
  python3 - <<PY
import pandas as pd, sys
fn = "${f}"
out = "${OUT}/" + "${base}" + ".compact.csv"
df = pd.read_csv(fn, sep="\\t", comment="#")
# HOMER column is usually "Distance to TSS"
dist_col = None
for c in df.columns:
    if c.strip().lower() == "distance to tss":
        dist_col = c
        break
if dist_col is None:
    raise SystemExit(f"Could not find 'Distance to TSS' column in {fn}. Columns: {list(df.columns)[:10]} ...")
df["is_promoter_2kb"] = df[dist_col].abs() <= 2000
df.to_csv(out, index=False)
print("[INFO] Wrote", out, "n=", len(df))
PY
done

echo "[INFO] Done. Files:"
ls -lh "${OUT}" | sed -n '1,200p'
