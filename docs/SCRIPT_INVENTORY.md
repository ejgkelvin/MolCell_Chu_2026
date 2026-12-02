# Source script inventory — 2026MolCell,Chu

Last reviewed: 2026-12-02.

**Legend:** `TO_RECOVER` = identified in past project discussion, but exact code not yet imported or verified. This is a tracking list, not evidence of a completed sync.

## CIDE gene and pathway response analyses

| Script | Status | Purpose |
| --- | --- | --- |
| `All20signatureRanking.R` | TO_RECOVER | Signature-level CIDE ranking |
| `AllGeneRanking.R` | TO_RECOVER | Gene-level CIDE ranking |
| `AllHallmarks.R` | TO_RECOVER | Hallmark/pathway associations |
| `CIDErankingSnakePlot_forCell.R` | TO_RECOVER | Gene ranking visualization |
| `INTERFERONsignatureRanking.R` | TO_RECOVER | IFN signature ranking |

Specific versions to identify: (1) CCNE1/CCNE2/CDK2/PTHLH/PXDN/SRPX2 and GZMA/GZMB/CD274/B2M ranking, (2) ranking direction reversal and label overlap fixes, (3) positively/negatively CIDE-response-correlated pathway plots.

## Other computational workflow families to audit

- RNA-seq differential expression and interferon/APM enrichment
- BRD4-related chromatin and phosphoproteomics figure scripts
- pSTAT1 CUT&RUN / ChIP-seq alignment, quantification, and visualization
- Malignant tumor-cell NMF gene programs (include only directly manuscript-relevant scripts)
- Human CRC Xenium spatial distances vs T cells (if manuscript-related)
- Mouse tumor Xenium treatment-naive analyses (if manuscript-related)
- Paired CDK-inhibitor clinical tumor single-cell analyses (if manuscript-related)

## Source recovery

Original O2 files must be located on the user's O2 filesystem. ChatGPT project discussions may contain script text and intermediate revisions, but importing them without cross-checking against the running O2 versions risks publishing outdated or incomplete source.

After recovery, record original path, hash, required packages, input data accession, figure association, and validation status for each file. Do not publish sensitive or unpublished patient-level material to the public repository.
