#!/usr/bin/env python3

import csv
import hashlib
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

manifests = sorted(
    (REPO / "docs").glob("*MANIFEST.tsv")
)

covered = set()
total_pass = 0
total_fail = 0

for manifest in manifests:

    passed = 0
    failed = 0

    with manifest.open() as f:

        for row in csv.DictReader(f, delimiter="\t"):

            relative = row["repository_path"]
            path = REPO / relative

            if not path.is_file():
                print("MISSING:", relative)
                failed += 1
                continue

            digest = hashlib.sha256(
                path.read_bytes()
            ).hexdigest()

            if digest != row["sha256"]:
                print("MISMATCH:", relative)
                failed += 1
                continue

            covered.add(relative)
            passed += 1

    print(
        f"{manifest.name:40s} "
        f"PASS={passed:5d} FAIL={failed:5d}"
    )

    total_pass += passed
    total_fail += failed

unexpected = []

for path in (REPO / "analysis").rglob("*"):

    if not path.is_file():
        continue

    relative = str(path.relative_to(REPO))

    if relative not in covered:
        unexpected.append(relative)

print("\n=== FINAL VERIFICATION ===")
print("Manifest files:", len(manifests))
print("Passed entries:", total_pass)
print("Failed entries:", total_fail)
print("Unique verified files:", len(covered))
print("Unmanifested analysis files:", len(unexpected))

for path in unexpected:
    print("UNMANIFESTED:", path)

if total_fail or unexpected:
    raise SystemExit(1)

print("PASS: All analysis files verified.")

