#!/usr/bin/env python3

import os
import csv
import shutil
import hashlib
import re
from pathlib import Path

ROOT = Path("/home/cc452/sicinskilab/cc452")
REPO = ROOT / "MolCell_Chu_2026"

PROJECTS = [
    "DU145_ATACseq",
    "HCC1806_ATACseq",
    "DU145_H3K27ac",
    "MB468_H3K27ac",
    "H3K27ac_Comb",
    "MCF7_H3K27ac",
    "MCF7_H3K27me3",
    "MCF7_H3K9ac",
    "MCF7_H3K9me3",
    "MCF7_integrative_bundle",
    "MCF7_K27integ",
    "DU145_pSTAT1_CUTRUN",
]

EXTENSIONS = {
    ".r", ".rmd", ".py", ".sh",
    ".slurm", ".sbatch", ".bash",
    ".pl", ".awk", ".smk", ".nf"
}

SKIP_DIRS = {
    ".git", "__pycache__", ".conda",
    "venv", ".venv", "fastq", "bam",
    "bigwig", "bigwigs", "logs", "log",
    "raw_data", "reference", "references",
    "genome", "genomes", "node_modules"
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

MAX_DEPTH = 5
MAX_BYTES = 5 * 1024 * 1024

manifest = []
flagged = []
missing = []

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def import_file(src, dest, project):

    if src.is_symlink():
        return False

    if src.stat().st_size > MAX_BYTES:
        flagged.append((str(src), "File exceeds size limit"))
        return False

    raw = src.read_bytes()

    if b"\x00" in raw:
        flagged.append((str(src), "Possible binary file"))
        return False

    text = raw.decode("utf-8", errors="replace")

    if SECRET_PATTERN.search(text):
        flagged.append((str(src), "Possible credential"))
        return False

    dest.parent.mkdir(parents=True, exist_ok=True)

    if not dest.exists() or sha256(src) != sha256(dest):
        shutil.copy2(src, dest)

    if sha256(src) != sha256(dest):
        raise RuntimeError(f"Checksum mismatch: {src}")

    manifest.append({
        "project": project,
        "source": str(src.relative_to(ROOT))
                  if ROOT in src.parents
                  else f"CIDE_Prioritization/{src.name}",
        "repository_path": str(dest.relative_to(REPO)),
        "bytes": src.stat().st_size,
        "sha256": sha256(src),
    })

    return True

# ------------------------------------------------------------
# Import selected epigenomics projects
# ------------------------------------------------------------

for project in PROJECTS:

    source = ROOT / project
    destination = REPO / "analysis" / "epigenomics" / project

    if not source.is_dir():
        missing.append(project)
        continue

    count = 0

    for current, dirs, files in os.walk(
            source, followlinks=False):

        current = Path(current)
        depth = len(current.relative_to(source).parts)

        dirs[:] = [
            d for d in dirs
            if d.lower() not in SKIP_DIRS
            and not d.startswith(".")
            and not (current / d).is_symlink()
        ]

        if depth >= MAX_DEPTH:
            dirs[:] = []

        for filename in sorted(files):

            src = current / filename

            if filename.startswith("."):
                continue

            if src.suffix.lower() not in EXTENSIONS:
                continue

            # Exclude automatically generated MACS2 model plots
            if filename.lower().endswith("_model.r"):
                continue

            rel = src.relative_to(source)
            dest = destination / rel

            if import_file(src, dest, project):
                count += 1

    print(f"{project:35s} {count:5d} scripts")

# ------------------------------------------------------------
# Include the previously copied CIDE files in the manifest
# ------------------------------------------------------------

cide_source = Path.home() / "CIDE_Prioritization"
cide_dest = REPO / "analysis/CIDE/CIDE_Prioritization"

for rel in [
    "src/generate_secreted_genes.py",
    "src/rank.py",
    "LICENSE",
    "README.md",
    "CHANGELOG.md",
]:
    src = cide_source / rel

    if src.is_file():
        import_file(src, cide_dest / rel, "CIDE_Prioritization")

# ------------------------------------------------------------
# Write checksum manifest
# ------------------------------------------------------------

manifest_path = REPO / "docs/O2_SCRIPT_MANIFEST.tsv"

with manifest_path.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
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
    writer.writerows(sorted(
        manifest,
        key=lambda x: x["repository_path"]
    ))

print("\n=== SYNCHRONIZATION SUMMARY ===")
print("Verified files:", len(manifest))
print("Flagged files:", len(flagged))
print("Missing directories:", len(missing))
print("Manifest:", manifest_path)

if flagged:
    print("\n=== FILES REQUIRING MANUAL REVIEW ===")
    for path, reason in flagged:
        print(reason, path, sep="\t")

if missing:
    print("\n=== MISSING DIRECTORIES ===")
    for project in missing:
        print(project)

print("\n=== LOCAL IMPORT COMPLETE ===")
print("No files have been committed or pushed.")

