
#!/usr/bin/env python
import os
import sys
import pathlib
from glob import glob

import pandas
from scipy import stats
from statsmodels.stats.multitest import multipletests

# -------------------------------------------------------------------
# Paths
# -------------------------------------------------------------------

# rank.py is in src/, repo root is its parent directory
base_path = pathlib.Path(__file__).resolve().parents[1]
data_path = base_path / "data"


# -------------------------------------------------------------------
# Helper: compute per-gene stats across cohorts
# -------------------------------------------------------------------

def matrix_row_stat(matrix_path, null_thres=0.05, included=None):
    """
    Compute per-gene median statistic and Wilcoxon p-value across cohorts.

    Parameters
    ----------
    matrix_path : str or Path
        Path to the CIDE immunotherapy matrix (rows = genes, cols = cohorts).
    null_thres : float
        Maximum allowed fraction of null values per gene.
    included : set or iterable, optional
        Optional subset of gene IDs to keep (applied *after* null filtering).

    Returns
    -------
    ICB_result : pandas.DataFrame
        Per-cohort statistics for each gene (rows = genes, cols = cohorts).
    result : pandas.DataFrame
        Per-gene summary statistics (med, p, FDR) indexed by gene.
    """
    ICB_result = pandas.read_csv(matrix_path, sep="\t", index_col=0)

    # Drop genes with too many missing values
    ICB_result = ICB_result.loc[ICB_result.isnull().mean(axis=1) <= null_thres]

    # Optional restriction to a subset of genes
    if included is not None:
        included = set(included)
        ICB_result = ICB_result.loc[ICB_result.index.intersection(included)]
        print("after restriction", ICB_result.shape)

    if ICB_result.shape[0] == 0:
        return None, None

    # Median across cohorts
    med = ICB_result.median(axis=1)
    med.name = "med"

    # Wilcoxon signed-rank test vs 0 for each gene
    def _wilcoxon_p(arr):
        arr2 = arr.loc[~arr.isnull() & (arr != 0)]
        if arr2.shape[0] == 0:
            return 1.0
        return stats.wilcoxon(arr2)[1]

    p = ICB_result.apply(_wilcoxon_p, axis=1)
    p.name = "p"

    result = pandas.concat([med, p], axis=1, join="inner")
    result["FDR"] = multipletests(result["p"], method="fdr_bh")[1]

    return ICB_result, result


# -------------------------------------------------------------------
# Main prioritization logic
# -------------------------------------------------------------------

def prioritize_genes(
    gene_set_file,
    pthres=0.05,
    qthres=0.05,
    null_thres=0.05,
    fthres=2,
    count_thres=3,
    med_thres=0.5,
):
    """
    Prioritize genes using CIDE immunotherapy statistics.

    Workflow:
      * compute per-gene med/p/FDR across all genes in the matrix
      * try to restrict to the user-provided gene set
          - if no overlap, fall back to using all genes (with a warning)
      * drop duplicate gene labels safely
      * write a full per-gene stats file with a proper 'gene' column:
            <gene_set_file>.rank.stat.xlsx
      * optionally write the Negative/Positive ranked subset to:
            <gene_set_file>.rank.xlsx
    """

    # ------------------------------------------------------------
    # 1) Up-regulated proteins in tumor (CPTAC)
    # ------------------------------------------------------------
    protein_upregulated = set()

    CPTAC_Path = data_path / "CPTAC"
    files = glob(str(CPTAC_Path / "*.Tumor-Normal.Protein.stat.gz"))
    for f in files:
        result_cptac = pandas.read_csv(f, sep="\t", index_col=0)
        flag = (result_cptac["med"] > 0) & (result_cptac["q"] < qthres)
        protein_upregulated.update(result_cptac.index[flag])

    print(len(protein_upregulated), "upregulated proteins in any CPTAC cohorts")

    # ------------------------------------------------------------
    # 2) CIDE immunotherapy matrix
    # ------------------------------------------------------------
    matrix_path = data_path / "merge_immunotherapy.expression.gz"

    # Output prefix (Excel files written next to the gene list)
    output_prefix = gene_set_file + ".rank"

    # ------------------------------------------------------------
    # 3) Read gene set file
    # ------------------------------------------------------------
    gene_set = set()
    with open(gene_set_file) as fin:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            # allow either one gene per line or tab-delimited
            for g in line.split("\t"):
                if g:
                    gene_set.add(g)

    # ------------------------------------------------------------
    # 4) Compute per-gene stats across ALL genes (no restriction here)
    # ------------------------------------------------------------
    ICB_result, result = matrix_row_stat(matrix_path, null_thres, included=None)

    if ICB_result is None or result is None:
        print("nothing to rank (matrix_row_stat returned empty)")
        return

    # Ensure unique gene labels
    ICB_result = ICB_result[~ICB_result.index.duplicated(keep="first")]
    result = result[~result.index.duplicated(keep="first")]

    # ------------------------------------------------------------
    # 5) Full stats: try to restrict to this gene set
    # ------------------------------------------------------------
    if len(gene_set) == 0:
        print("WARNING: gene set is empty; using all genes in matrix.")
        stats_full = result.copy()
    else:
        stats_full = result.reindex(gene_set).dropna()
        if stats_full.shape[0] == 0:
            print("WARNING: no overlap between gene set and CIDE matrix; using all genes.")
            stats_full = result.copy()

    # Write full stats with a proper 'gene' column
    stats_full_export = stats_full.rename_axis("gene").reset_index()
    stats_full_export.to_excel(
        gene_set_file + ".rank.stat.xlsx",
        index=False,
    )

    # If you only care about stats (for plotting), you can stop here.
    # The rest builds Negative / Positive ranked subsets.
    if stats_full.shape[0] == 0:
        print("nothing to rank in this gene set (after fallback)")
        return

    # From here on, work with a copy indexed by gene
    result_sig = stats_full.copy()

    # ------------------------------------------------------------
    # 6) Significance filtering on p/FDR
    # ------------------------------------------------------------
    flag = (result_sig["p"] < pthres) & (result_sig["FDR"] < qthres)
    result_sig = result_sig.loc[flag]

    if result_sig.shape[0] == 0:
        print(0, "negative genes")
        print(0, "positive genes")
        return

    # ------------------------------------------------------------
    # 7) Count strong negative / positive cohorts per gene
    # ------------------------------------------------------------
    neg_count = (ICB_result < -fthres).sum(axis=1)
    pos_count = (ICB_result > fthres).sum(axis=1)
    diff = neg_count - pos_count

    # Align diff to the significant genes subset
    diff_sub = diff.loc[result_sig.index]

    # ------------------------------------------------------------
    # 8) Anti-immune (negative) genes
    # ------------------------------------------------------------
    flag_anti = (result_sig["med"] < -med_thres) & (diff_sub >= count_thres)
    result_anti = result_sig.loc[flag_anti].sort_values("med")
    print(result_anti.shape[0], "negative genes")

    # ------------------------------------------------------------
    # 9) Pro-immune (positive) genes
    # ------------------------------------------------------------
    flag_pro = (result_sig["med"] > med_thres) & (diff_sub <= -count_thres)
    result_pro = result_sig.loc[flag_pro].sort_values("med", ascending=False)

    # Keep only genes that are also upregulated proteins in tumor
    if result_pro.shape[0] > 0:
        result_pro = result_pro.loc[result_pro.index.intersection(protein_upregulated)]
    print(result_pro.shape[0], "positive genes")

    if result_anti.shape[0] == 0 and result_pro.shape[0] == 0:
        # Nothing to write for ranked Excel
        return

    # ------------------------------------------------------------
    # 10) Combined ranked table & write Excel
    # ------------------------------------------------------------
    writer = pandas.ExcelWriter(output_prefix + ".xlsx", engine="xlsxwriter")

    if result_anti.shape[0] > 0:
        result_anti.to_excel(writer, sheet_name="Negative")

    if result_pro.shape[0] > 0:
        result_pro.to_excel(writer, sheet_name="Positive")

    format_number = writer.book.add_format(
        {"num_format": "#,##0.000", "align": "center"}
    )
    format_stat = writer.book.add_format(
        {"num_format": "0.00E+00", "align": "center"}
    )

    for worksheet_name in writer.sheets:
        worksheet = writer.sheets[worksheet_name]
        worksheet.set_column(1, 1, None, format_number)
        worksheet.set_column(2, 3, None, format_stat)
        worksheet.set_zoom(200)
        worksheet.freeze_panes(1, 1)

    writer.close()


# -------------------------------------------------------------------
# Entry point
# -------------------------------------------------------------------

def main():
    if len(sys.argv) < 2 or not os.path.exists(sys.argv[1]):
        sys.stderr.write("Please input a gene set\n")
        return 1

    prioritize_genes(sys.argv[1])
    return 0


if __name__ == "__main__":
    main()

