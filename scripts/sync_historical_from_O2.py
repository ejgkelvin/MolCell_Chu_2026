#!/usr/bin/env python3

import os
import csv
import re
import shutil
import hashlib
from pathlib import Path
from collections import Counter

LAB = Path.home() / "sicinskilab"
REPO = LAB / "cc452/MolCell_Chu_2026"
RESULTS = LAB / "results"
RAW = LAB / "raw_data"

EXTENSIONS = {
    ".r", ".rmd", ".py", ".sh",
    ".slurm", ".sbatch", ".bash",
    ".pl", ".awk", ".nf", ".smk"
}

MAX_BYTES = 5 * 1024 * 1024
MAX_DEPTH = 2

SKIP_DIRS = {
    ".git", "__pycache__", "logs", "log",
    "fastq", "bam", "bigwig", "bigwigs",
    "aux_info", "bootstrap", "reference",
    "references", "genome", "genomes",
    "venv", ".venv", ".conda"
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

BOWTIE_PROJECTS = [
    "DU145AA_FlagCutRun",
    "DU145AA_H3K27ac",
    "DU145AA_H3K4me3",
    "DU145as_H3K27ac",
    "DU145_BRD4ChIPseq",
    "DU145_E1_BRD4CUTRUN",
    "DU145_H3K27ac",
    "DU145_H3K4me3",
    "DU145_PDL1ChIPseq",
    "DU145_PDL1CUTRUN",
    "MB468_BRD4CUTRUN",
    "MB468_H3K27ac",
    "MCF7_BRD4CUTRUN",
    "MycChIP220509",
    "PC3_BRD4ChIPseq",
]

MACS2_PROJECTS = [
    "CD8T_BRD4CUTRUN",
    "CT26_BRD4ChIPseq",
    "DU145AA_FlagCutRun",
    "DU145AA_H3K27ac",
    "DU145AA_H3K4me3",
    "DU145as_H3K27ac",
    "DU145_ATACseq",
    "DU145_BRD4ChIPseq",
    "DU145_E1overexp_BRD4CUTRUN",
    "DU145_H3K27ac",
    "DU145_H3K4me3",
    "GEO_Download",
    "HCC1806_ATACseq",
    "MB468_BRD4CUTRUN",
    "MB468_H3K27ac",
    "MCF7_H3K27ac",
    "MCF7_H3K27me3",
    "Myc_ChIPseq_220615",
    "Myc_ChIPseq_Zheqi",
]

DEEPTOOLS_PROJECTS = [
    "CD8T_BRD4CUTRUN",
    "DU145AA_FlagCutRun",
    "DU145AA_H3K27ac",
    "DU145AA_H3K4me3",
    "DU145as_H3K27ac",
    "DU145_ATACseq",
    "DU145_BRD4ChIP",
    "DU145_E1overexp_BRD4CUTRUN",
    "DU145_H3K27ac",
    "DU145_H3K4me3",
    "DU145_PDL1ChIP",
    "DU145_PDL1CUTRUN",
    "GEO_database",
    "HCC1806_ATACseq",
    "MB468_BRD4CUTRUN",
    "MB468_H3K27ac",
    "MCF7_BRD4CUTRUN",
    "PC3_BRD4ChIPseq",
]

RNA_PROJECTS = [
    "CD8Tactivate_RNAseq",
    "CD8T_TagtoJQ1_RNAseq",
    "CT26_E1overexp_RNAseq",
    "CT26_JQ1_sgPDL1_RNAseq",
    "CT26K2KO_RNAseq",
    "CT26PDLsKOvsTKO_RNAseq",
    "DC1_TagtoJQ1_RNAseq",
    "DU145_E1overexp_RNAseq",
    "DU145PFJQ1_RNAseq",
    "HCC1806sgK2RNAseq",
    "MC38K2KO_JQ1_RNAseq",
    "MC38_sgPDL1_RNAseq",
    "PC3PFJQ1_RNAseq",
    "PF_RNAseq",
]

RAW_CHROMATIN_PROJECTS = [
    "DU145_H3K27ac",
    "DU145_H3K4me3",
    "PC3_BRD4ChIPseq",
]

manifest = []
flagged = []
missing = []
counts = Counter()

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def copy_script(src, dst, group):

    if src.is_symlink() or not src.is_file():
        return

    if src.suffix.lower() not in EXTENSIONS:
        return

    if src.name.startswith("."):
        return

    if src.name.lower().endswith("_model.r"):
        return

    if src.stat().st_size > MAX_BYTES:
        flagged.append((src, "Exceeds size limit"))
        return

    raw = src.read_bytes()

    if b"\x00" in raw:
        flagged.append((src, "Possible binary"))
        return

    if SECRET_PATTERN.search(
        raw.decode("utf-8", errors="replace")
    ):
        flagged.append((src, "Possible credential"))
        return

    dst.parent.mkdir(parents=True, exist_ok=True)

    if dst.is_symlink():
        raise RuntimeError(f"Unexpected symlink: {dst}")

    if not dst.exists() or sha256(src) != sha256(dst):
        shutil.copy2(src, dst)

    digest = sha256(src)

    if digest != sha256(dst):
        raise RuntimeError(f"Checksum mismatch: {src}")

    manifest.append({
        "project": group,
        "source": str(src.relative_to(LAB)),
        "repository_path": str(dst.relative_to(REPO)),
        "bytes": src.stat().st_size,
        "sha256": digest
    })

    counts[group] += 1

def import_directory(src, dst, group, max_depth=MAX_DEPTH):

    if not src.is_dir():
        missing.append(str(src))
        return

    for current, dirs, files in os.walk(
        src, followlinks=False
    ):

        current = Path(current)
        depth = len(current.relative_to(src).parts)

        dirs[:] = [
            d for d in dirs
            if d.lower() not in SKIP_DIRS
            and not d.startswith(".")
            and not d.lower().endswith(".salmon")
            and not (current / d).is_symlink()
        ]

        if depth >= max_depth:
            dirs[:] = []

        for filename in sorted(files):

            file = current / filename
            rel = file.relative_to(src)

            copy_script(
                file,
                dst / rel,
                group
            )

def import_projects(src, dst, projects, group):

    print(f"\n=== {group} ===", flush=True)

    for project in projects:

        before = counts[group]

        import_directory(
            src / project,
            dst / project,
            group
        )

        count = counts[group] - before

        print(
            f"{project:40s} {count:5d}",
            flush=True
        )

EPI = REPO / "analysis/epigenomics/historical"
RNA = REPO / "analysis/transcriptomics/historical"

# ------------------------------------------------------------
# Bowtie2
# ------------------------------------------------------------

import_projects(
    RESULTS / "bowtie2-2.2.9/Chen",
    EPI / "bowtie2",
    BOWTIE_PROJECTS,
    "historical_bowtie2"
)

for filename in [
    "batch_bamCoverage_hg38.sh",
    "batch_bamCoverage_hg38.slurm"
]:

    copy_script(
        RESULTS / "bowtie2-2.2.9/Chen" / filename,
        EPI / "bowtie2" / filename,
        "historical_bowtie2"
    )

# ------------------------------------------------------------
# MACS2, including corrected FlagCutRun directory
# ------------------------------------------------------------

import_projects(
    RESULTS / "macs2-2.1.1.20160309/Chen",
    EPI / "macs2",
    MACS2_PROJECTS,
    "historical_macs2"
)

# ------------------------------------------------------------
# BEDTools
# ------------------------------------------------------------

import_directory(
    RESULTS / "bedtools2.27.1/Chen",
    EPI / "bedtools",
    "historical_bedtools"
)

# ------------------------------------------------------------
# deepTools
# ------------------------------------------------------------

import_projects(
    RESULTS / "deeptools2.5.3/Chen",
    EPI / "deeptools",
    DEEPTOOLS_PROJECTS,
    "historical_deeptools"
)

# ------------------------------------------------------------
# RNA-seq preprocessing and quantification scripts
# ------------------------------------------------------------

import_projects(
    RAW / "Chen",
    RNA / "raw_data_processing",
    RNA_PROJECTS,
    "historical_RNAseq"
)

# ------------------------------------------------------------
# Chromatin sequencing preprocessing
# ------------------------------------------------------------

import_projects(
    RAW / "Chen",
    EPI / "raw_data_processing",
    RAW_CHROMATIN_PROJECTS,
    "historical_chromatin_preprocessing"
)

# ------------------------------------------------------------
# LISA
# ------------------------------------------------------------

import_directory(
    RESULTS / "LISA/LISA_DU145_E1down",
    EPI / "LISA/LISA_DU145_E1down",
    "historical_LISA"
)

# ------------------------------------------------------------
# Historical checksum manifest
# ------------------------------------------------------------

manifest_file = REPO / "docs/HISTORICAL_SCRIPT_MANIFEST.tsv"

with manifest_file.open("w", newline="") as f:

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

    writer.writerows(
        sorted(
            manifest,
            key=lambda x: x["repository_path"]
        )
    )

print("\n=== HISTORICAL IMPORT SUMMARY ===")

for group, count in sorted(counts.items()):
    print(f"{group:40s} {count:6d}")

print("-----------------------------------------------")
print("Total verified historical scripts:", len(manifest))
print("Flagged files:", len(flagged))
print("Missing directories:", len(missing))

if flagged:
    print("\n=== FLAGGED FILES ===")
    for path, reason in flagged:
        print(reason, path, sep="\t")

if missing:
    print("\n=== MISSING DIRECTORIES ===")
    for path in missing:
        print(path)

print("\nManifest:", manifest_file)
print("No files committed or pushed.")

