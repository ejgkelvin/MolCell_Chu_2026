# Molecular Cell — Chu et al. (2026): analysis code

Code repository for **Cyclin E–CDK2 regulates cancer cell transcriptional program and response to immunotherapy through BRD4** (*Molecular Cell*, 2026; DOI: [10.1016/j.molcel.2026.08.007](https://doi.org/10.1016/j.molcel.2026.08.007)).

## Scope

This repository is intended to collect source scripts used for figures, computational analyses, validations, and relevant follow-up analyses in the `2026MolCell,Chu` ChatGPT project and the corresponding O2 workflows.

| Directory | Intended content |
| --- | --- |
| `analysis/CIDE/` | CIDE gene rankings; checkpoint response associations; Hallmark/pathway correlation plots; figure generation |
| `analysis/transcriptomics/` | RNA-seq contrasts, interferon signatures, enrichment and visualizations |
| `analysis/epigenomics/` | BRD4, pSTAT1 CUT&RUN/ChIP-seq and associated peak/annotation analyses |
| `analysis/scRNAseq/` | Relevant tumor scRNA-seq gene-program analyses, where directly linked to this work |
| `analysis/spatial/` | Xenium tumor–T-cell spatial analyses, where directly linked to this work |
| `scripts/` | Reusable utilities and cluster batch scripts |
| `docs/` | Workflow inventory, dependencies, provenance, and reproduction instructions |

**Status: repository initialized; computational source scripts still need to be collected from their authoritative locations.** Do not treat placeholders or descriptions as uploaded source code.

### Known CIDE scripts to recover

- `All20signatureRanking.R`
- `AllGeneRanking.R`
- `AllHallmarks.R`
- `CIDErankingSnakePlot_forCell.R`
- `INTERFERONsignatureRanking.R`

These script names were used in the project discussion but their verified contents have not yet been imported. Preserve original versions and document any later plotting changes (e.g., reversing the gene-rank axis) as separate, traceable revisions.

## Data and security

Code only by default. **Do not commit** raw patient-derived data, donor-level metadata, protected clinical information, unpublished confidential results, Git credentials, access tokens, SSH keys, or large binary outputs. Prefer public data accession IDs and reproducible acquisition instructions.

## Reproducibility convention

Each imported workflow should record: original source directory; original filename; purpose and linked figure; data accession/inputs; environment and dependencies; exact command; expected outputs; and provenance of corrections. O2 SLURM jobs should be paired with automatic status-check commands.

## Sync strategy

1. Inventory original scripts from O2 and earlier project attachments.
2. Compare duplicates/versions; retain analysis-generating scripts and exclude throwaway debug snippets.
3. Audit contents for sensitive information and hardcoded local secrets.
4. Import verified scripts in organized directories, maintaining filenames and provenance.
5. Record changes in Git commits; review differences before each subsequent sync.
