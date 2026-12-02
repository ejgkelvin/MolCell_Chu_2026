#!/usr/bin/env python3

import csv
import re
import shutil
import hashlib
from pathlib import Path

LAB = Path.home() / "sicinskilab"
REPO = LAB / "cc452/MolCell_Chu_2026"
DEST = REPO / "analysis/shared_pipeline"

GROUPS = {
    "salmon": (
        "results/salmon1.4.0",
        [
            "salmonIndex_hg38.slurm",
            "salmonIndex_mm10.slurm",
        ]
    ),

    "bowtie2": (
        "results/bowtie2-2.2.9",
        [
            "batch_bamCoverage_hg38.sh",
            "batch_bamCoverage_hg38_submitJob.sh",
            "batch_bamCoverage_mm10.sh",
            "batch_bamCoverage_mm10.slurm",
            "batch_samtoolsSambambaProcessing_chatGPT.slurm",
        ]
    ),

    "bowtie2/archivedScripts": (
        "results/bowtie2-2.2.9/archivedScripts",
        [
            "batch_bamCoverage_hg38.sh",
            "batch_bowtie2_hg38_noSambamba.sh",
            "batch_bowtie2_hg38_pairedEnd.slurm",
            "batch_bowtie2_hg38_PE1.sh",
            "batch_bowtie2_hg38_PE.sh",
            "batch_bowtie2_hg38_PE.slurm",
            "batch_bowtie2_hg38.sh",
            "batch_bowtie2_hg38.slurm",
            "batch_bowtie2_mm10.sh",
            "batch_bowtie2_mm10.slurm",
            "batch_igvtools_count.sh",
            "batch_igvtools_count.slurm",
            "batch_samtoolsSambambaProcessing.sh",
            "batch_samtoolsSambambaProcessing.slurm",
            "samtoolsMerge.slurm",
            "samtoolsSambambaProcessing_noCleanUp.slurm",
            "samtoolsSambambaProcessing.slurm",
            "samtoolsToFastq.slurm",
        ]
    ),

    "macs2": (
        "results/macs2-2.1.1.20160309",
        [
            "batch_macs2_broadPeak.sh",
            "batch_macs2_broadPeak.slurm",
            "batch_macs2.sh",
            "batch_macs2.slurm",
            "macs2_broad.slurm",
            "macs2_instructions.txt",
            "macs2.slurm",
        ]
    ),

    "data_acquisition": (
        "raw_data",
        [
            "batch_fasterq-dump.sh",
            "batch_fasterq-dump.slurm",
            "batch_fastq-dump_pairEnd.sh",
            "batch_fastq-dump_pairEnd.slurm",
            "batch_gzip.slurm",
        ]
    ),

    "STAR": (
        "raw_data",
        [
            "batch_STAR_hg38.sh",
            "batch_STAR_hg38.slurm",
            "batch_STAR_mm10.sh",
            "batch_STAR_mm10.slurm",
            "batch_STAR.sh",
        ]
    ),
}

SECRET_PATTERN = re.compile(
    r"BEGIN (?:RSA |OPENSSH |EC )?PRIVATE KEY"
    r"|ghp_[A-Za-z0-9]{20,}"
    r"|github_pat_[A-Za-z0-9_]{20,}"
    r"|AKIA[A-Z0-9]{16}"
    r"|(?:password|passwd|api_key|access_token)"
    r"\s*=\s*[\"'][^\"'\n]{4,}[\"']",
    re.IGNORECASE
)

manifest = []
missing = []
flagged = []

for group, (source_dir, filenames) in GROUPS.items():

    print(f"\n=== {group} ===")

    for name in filenames:

        src = LAB / source_dir / name
        dst = DEST / group / name

        if not src.is_file() or src.is_symlink():
            missing.append(str(src))
            continue

        raw = src.read_bytes()

        if (
            len(raw) > 5 * 1024 * 1024
            or b"\x00" in raw
            or SECRET_PATTERN.search(
                raw.decode("utf-8", errors="replace")
            )
        ):
            flagged.append(str(src))
            continue

        dst.parent.mkdir(parents=True, exist_ok=True)

        shutil.copy2(src, dst)

        digest = hashlib.sha256(raw).hexdigest()

        if hashlib.sha256(dst.read_bytes()).hexdigest() != digest:
            raise RuntimeError(f"Checksum mismatch: {src}")

        manifest.append({
            "project": f"shared_{group}",
            "source": str(src.relative_to(LAB)),
            "repository_path": str(dst.relative_to(REPO)),
            "bytes": len(raw),
            "sha256": digest
        })

        print("PASS:", name)

out = REPO / "docs/SHARED_PIPELINE_MANIFEST.tsv"

with out.open("w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=[
            "project",
            "source",
            "repository_path",
            "bytes",
            "sha256"
        ],
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(manifest)

print("\n=== SHARED PIPELINE SUMMARY ===")
print("Verified files:", len(manifest))
print("Missing files:", len(missing))
print("Flagged files:", len(flagged))

for path in missing:
    print("MISSING:", path)

for path in flagged:
    print("FLAGGED:", path)

print("Manifest:", out)

if missing or flagged:
    raise SystemExit(1)

print("PASS: Shared pipeline import complete.")

