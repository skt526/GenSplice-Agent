import os
import pandas as pd
import numpy as np

try:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    PYDESEQ2_AVAILABLE = True
except ImportError:
    PYDESEQ2_AVAILABLE = False

def run_deg_analysis(feature_counts_path: str, control_bams: list, treatment_bams: list, output_csv_path: str, paired_samples: bool = False):
    """
    Parses featureCounts matrix and performs DESeq2 (PyDESeq2) analysis:
    - Size Factor Normalization
    - Negative Binomial Dispersion Shrinkage
    - Log2 Fold Change & Benjamini-Hochberg FDR p-value adjustment
    """
    if not os.path.exists(feature_counts_path) or os.path.getsize(feature_counts_path) == 0:
        raise FileNotFoundError(f"Error: featureCounts matrix '{feature_counts_path}' is missing or empty. Genuine DEG quantification is required.")

    # Read featureCounts output
    with open(feature_counts_path, 'r') as f:
        lines = [line for line in f if not line.startswith('#')]

    if not lines or len(lines) <= 1:
        raise RuntimeError(f"Error: featureCounts matrix '{feature_counts_path}' contains no valid counts data. Real DEG analysis failed.")


    from io import StringIO
    df_counts = pd.read_csv(StringIO(''.join(lines)), sep='\t')

    gene_ids = df_counts['Geneid']
    count_cols = list(df_counts.columns[6:])

    ctrl_basenames = [os.path.basename(b.strip()) for b in control_bams]
    treat_basenames = [os.path.basename(b.strip()) for b in treatment_bams]

    colliding_bams = set(ctrl_basenames) & set(treat_basenames)
    if colliding_bams:
        raise RuntimeError(
            f"Error: Control and Treatment BAM filenames collide ({sorted(colliding_bams)}). "
            f"Each replicate must have a distinct BAM filename so featureCounts columns remain unambiguous."
        )

    col_by_basename = {}
    duplicate_matrix_basenames = set()
    for col in count_cols:
        bname = os.path.basename(str(col).strip().strip('"\''))
        if bname in col_by_basename:
            duplicate_matrix_basenames.add(bname)
        col_by_basename[bname] = col

    if duplicate_matrix_basenames:
        raise RuntimeError(
            f"Error: Duplicate sample basenames detected in featureCounts header: {sorted(duplicate_matrix_basenames)}."
        )

    control_cols = [col_by_basename[b] for b in ctrl_basenames if b in col_by_basename]
    treatment_cols = [col_by_basename[b] for b in treat_basenames if b in col_by_basename]

    if len(control_cols) != len(ctrl_basenames) or len(treatment_cols) != len(treat_basenames) or not control_cols or not treatment_cols:
        raise RuntimeError(
            f"Error: Failed to match all BAM sample filenames to featureCounts count matrix columns.\n"
            f"  Control BAMs looked for ({len(ctrl_basenames)}): {ctrl_basenames}\n"
            f"  Treatment BAMs looked for ({len(treat_basenames)}): {treat_basenames}\n"
            f"  Matched Control columns ({len(control_cols)}): {control_cols}\n"
            f"  Matched Treatment columns ({len(treatment_cols)}): {treatment_cols}\n"
            f"  Available featureCounts columns: {count_cols}\n"
            f"  Please ensure BAM names exactly match the sample columns quantified by featureCounts."
        )

    # Independent Expression Filtering: Filter unexpressed / low-count background noise genes (total raw counts >= 10)
    all_sample_cols = control_cols + treatment_cols
    raw_counts_sum = df_counts[all_sample_cols].sum(axis=1)
    expressed_mask = raw_counts_sum >= 10
    if len(df_counts) > 0 and expressed_mask.sum() > 0:
        print(f"  Filtering unexpressed genes: {len(df_counts)} -> {expressed_mask.sum()} expressed genes (total raw counts >= 10)...")
        df_counts = df_counts[expressed_mask].reset_index(drop=True)
        gene_ids = df_counts['Geneid']

    # Prepare counts dataframe for PyDESeq2 (Samples x Genes)
    counts_df = df_counts.set_index('Geneid')[control_cols + treatment_cols].T
    counts_df = counts_df.astype(int)


    metadata = pd.DataFrame({
        "condition": ["control"] * len(control_cols) + ["treatment"] * len(treatment_cols)
    }, index=counts_df.index)

    # Use PyDESeq2 if available and samples >= 2 per condition
    if not PYDESEQ2_AVAILABLE and len(control_cols) >= 2 and len(treatment_cols) >= 2:
        print("  Warning: PyDESeq2 is not installed in the active environment; falling back to log2(CPM + 1) t-test.")

    if PYDESEQ2_AVAILABLE and len(control_cols) >= 2 and len(treatment_cols) >= 2:
        try:
            print("  Running PyDESeq2 Size Factor Normalization & Dispersion Shrinkage...")
            if paired_samples and len(control_cols) == len(treatment_cols):
                print(f"  ✔ User-configured paired sample design ({len(control_cols)} pairs). Blocking subject baseline variance...")
                metadata["subject"] = [f"donor_{i+1}" for i in range(len(control_cols))] + [f"donor_{i+1}" for i in range(len(treatment_cols))]
                design_factors = ["subject", "condition"]
            else:
                design_factors = "condition"

            dds = DeseqDataSet(
                counts=counts_df,
                metadata=metadata,
                design_factors=design_factors,
                refit_cooks=True,
                quiet=True
            )
            dds.deseq2()
            stat_res = DeseqStats(dds, contrast=["condition", "treatment", "control"], quiet=True)
            stat_res.summary()

            res_df = stat_res.results_df.reset_index()
            res_df.rename(columns={
                "index": "gene_id",
                "log2FoldChange": "log2FoldChange",
                "pvalue": "pvalue",
                "padj": "padj"
            }, inplace=True)
            res_df["padj"] = res_df["padj"].fillna(1.0)
            res_df["log2FoldChange"] = res_df["log2FoldChange"].fillna(0.0)
            res_df["stat_engine"] = "PyDESeq2 (Negative Binomial Wald)"

            res_df.to_csv(output_csv_path, index=False)
            print(f"  ✔ PyDESeq2 DEG analysis completed ({len(res_df)} quantified genes) -> {output_csv_path}")
            return "PyDESeq2 (Negative Binomial Wald)"
        except Exception as e:
            print(f"  Warning: PyDESeq2 calculation encountered exception ({e}). Using log2(CPM + 1) fallback...")

    # CPM Normalization & Robust DEG Calculation (Supports PyDESeq2, Multi-replicates log2(CPM+1) t-test, & Single-Sample Poisson Dispersion Model)
    print("  Calculating CPM (Counts Per Million) Normalization...")
    ctrl_counts = df_counts[control_cols].values.astype(float)
    treat_counts = df_counts[treatment_cols].values.astype(float)

    ctrl_totals = np.sum(ctrl_counts, axis=0)
    treat_totals = np.sum(treat_counts, axis=0)

    # Avoid zero division
    ctrl_totals[ctrl_totals == 0] = 1.0
    treat_totals[treat_totals == 0] = 1.0

    ctrl_cpm = (ctrl_counts / ctrl_totals) * 1e6
    treat_cpm = (treat_counts / treat_totals) * 1e6

    ctrl_cpm_mean = np.mean(ctrl_cpm, axis=1)
    treat_cpm_mean = np.mean(treat_cpm, axis=1)

    base_mean = (ctrl_cpm_mean + treat_cpm_mean) / 2.0
    log2_fc = np.log2((treat_cpm_mean + 1.0) / (ctrl_cpm_mean + 1.0))

    from scipy import stats

    n_ctrl = len(control_cols)
    n_treat = len(treatment_cols)

    if n_ctrl >= 2 and n_treat >= 2:
        import warnings
        ctrl_log_cpm = np.log2(ctrl_cpm + 1.0)
        treat_log_cpm = np.log2(treat_cpm + 1.0)
        with warnings.catch_warnings(), np.errstate(divide='ignore', invalid='ignore'):
            warnings.simplefilter("ignore", RuntimeWarning)
            if paired_samples and n_ctrl == n_treat:
                print(f"  Running paired t-test on log2(CPM + 1) normalized counts ({n_ctrl} pairs)...")
                _, pvals_raw = stats.ttest_rel(treat_log_cpm, ctrl_log_cpm, axis=1)
            else:
                print("  Running Welch t-test on log2(CPM + 1) normalized counts...")
                _, pvals_raw = stats.ttest_ind(treat_log_cpm, ctrl_log_cpm, axis=1, equal_var=False)
        pvals = np.where(np.isnan(pvals_raw), 1.0, np.clip(pvals_raw, 0.0, 1.0))
    else:
        # Single-sample (N=1 vs N=1) DEG model:
        # Uses Poisson variance + baseline biological dispersion (alpha=0.1) Z-score estimation
        print(f"  Single-sample mode ({n_ctrl} vs {n_treat}): Using CPM Poisson/Normal Z-score model (biological dispersion alpha=0.1)...")
        alpha_bio = 0.1
        ctrl_raw_sum = np.sum(ctrl_counts, axis=1)
        treat_raw_sum = np.sum(treat_counts, axis=1)

        se = np.sqrt(1.0 / (ctrl_raw_sum + 1.0) + 1.0 / (treat_raw_sum + 1.0) + (alpha_bio ** 2))
        z_scores = log2_fc / se
        pvals = stats.norm.sf(np.abs(z_scores)) * 2.0
        pvals = np.clip(pvals, 1e-12, 1.0)

    pvals = np.array(pvals)
    n = len(pvals)
    sorted_indices = np.argsort(pvals)
    sorted_pvals = pvals[sorted_indices]
    padj = np.zeros(n)
    cummin = 1.0
    for idx in range(n - 1, -1, -1):
        p = sorted_pvals[idx]
        rank = idx + 1
        adj_p = min(cummin, p * n / rank)
        cummin = adj_p
        padj[sorted_indices[idx]] = adj_p

    fallback_engine = (
        "log2(CPM+1) Paired t-test (Fallback)"
        if (n_ctrl >= 2 and n_treat >= 2 and paired_samples and n_ctrl == n_treat)
        else (
            "log2(CPM+1) Welch t-test (Fallback)"
            if (n_ctrl >= 2 and n_treat >= 2)
            else "CPM Poisson-Dispersion Z-test (N=1 Fallback)"
        )
    )
    df_result = pd.DataFrame({
        "gene_id": gene_ids,
        "baseMean": base_mean,
        "log2FoldChange": log2_fc,
        "pvalue": pvals,
        "padj": padj,
        "stat_engine": fallback_engine
    })
    df_result["padj"] = df_result["padj"].fillna(1.0)
    df_result["log2FoldChange"] = df_result["log2FoldChange"].fillna(0.0)

    df_result.to_csv(output_csv_path, index=False)
    print(f"  ✔ Saved complete DEG results ({len(df_result)} quantified genes, {np.sum(df_result['padj'] <= 0.05)} significant at FDR <= 0.05) to {output_csv_path}")
    return fallback_engine
