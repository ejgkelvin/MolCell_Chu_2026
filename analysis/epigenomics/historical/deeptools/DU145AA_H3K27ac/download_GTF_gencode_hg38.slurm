#!/bin/bash
#SBATCH --job-name=dl_GTF_hg38
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=dl_GTF_hg38.%j.out
#SBATCH --error=dl_GTF_hg38.%j.err

set -euo pipefail

# -----------------------------
# Settings (EDIT if desired)
# -----------------------------
OUTDIR="./annotation"
mkdir -p "${OUTDIR}"

# Pick a GENCODE release (stable recent; change if you need a specific one)
REL="47"

URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${REL}/gencode.v${REL}.annotation.gtf.gz"

GTF_GZ="${OUTDIR}/gencode.v${REL}.annotation.gtf.gz"
GTF="${OUTDIR}/gencode.v${REL}.annotation.gtf"

echo "[1/3] Download: ${URL}"
if command -v curl >/dev/null 2>&1; then
  curl -L --fail --retry 5 --retry-delay 3 -o "${GTF_GZ}" "${URL}"
elif command -v wget >/dev/null 2>&1; then
  wget -O "${GTF_GZ}" "${URL}"
else
  echo "ERROR: neither curl nor wget found on PATH." >&2
  exit 1
fi

echo "[2/3] Quick integrity checks ..."
[[ -s "${GTF_GZ}" ]] || { echo "ERROR: downloaded file is empty: ${GTF_GZ}" >&2; exit 1; }

# gzip test (fails fast if corrupted)
gzip -t "${GTF_GZ}"

echo "[3/3] Decompress to .gtf ..."
gzip -dc "${GTF_GZ}" > "${GTF}"

# sanity: confirm file looks like a GTF
head -n 5 "${GTF}" | sed 's/\t/  /g'
echo "Lines in GTF: $(wc -l < "${GTF}")"
echo "Wrote:"
echo "  ${GTF_GZ}"
echo "  ${GTF}"

