#!/usr/bin/env python3
"""
Empirical Benchmark: Polars vs. Pandas Tabular Join, Deduplication & Partitioning Engine
========================================================================================
Measures wall-clock execution latency and in-memory DataFrame footprint on a realistic
genome-wide RNA-seq workload (25,000 expressed genes x 150,000 rMATS splicing events
across SE, RI, MXE, A5SS, and A3SS).

Usage:
    conda run -n gensplice-agent python3 scripts/benchmark_polars_vs_pandas.py
"""

import argparse
import gc
import json
import os
import platform
import statistics
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from core.deg_loader import load_deg_data
from core.merger import merge_deg_and_rmats
from core.rmats_loader import load_rmats_data


def build_synthetic_genome_wide_tables(n_genes: int = 25_000, n_events: int = 150_000, seed: int = 42):
    rng = np.random.default_rng(seed)

    gene_nums = np.arange(1, n_genes + 1)
    versions = rng.integers(1, 20, size=n_genes)
    deg_gene_ids = [f"ENSG{num:011d}.{ver}" for num, ver in zip(gene_nums, versions)]
    deg_symbols = [f"GENE_{num}" if num % 25 != 0 else "NA" for num in gene_nums]
    lfc = rng.normal(0.0, 0.9, size=n_genes).round(5)
    deg_p = rng.uniform(1e-8, 1.0, size=n_genes)
    deg_fdr = np.minimum(1.0, deg_p * 5.0)

    df_deg_pl = pl.DataFrame(
        {
            "gene_id": deg_gene_ids,
            "geneSymbol": deg_symbols,
            "log2FoldChange": lfc,
            "deg_pvalue": deg_p,
            "deg_fdr": deg_fdr,
            "stat_engine": ["PyDESeq2 (Negative Binomial Wald)"] * n_genes,
        }
    )

    ev_gene_idx = rng.integers(0, n_genes, size=n_events)
    ev_gene_ids = [deg_gene_ids[i] for i in ev_gene_idx]
    ev_symbols = [deg_symbols[i] for i in ev_gene_idx]
    event_classes = np.array(["SE", "RI", "MXE", "A5SS", "A3SS"])
    ev_types = event_classes[rng.integers(0, 5, size=n_events)]
    dpsi = rng.uniform(-0.85, 0.85, size=n_events).round(4)
    as_p = rng.beta(0.35, 2.5, size=n_events)
    as_fdr = np.minimum(1.0, as_p * 3.0)
    strands = np.where(rng.integers(0, 2, size=n_events) == 0, "+", "-")
    starts = rng.integers(10_000, 50_000_000, size=n_events)
    coords = [
        f"chr{(i % 22) + 1}:{s}-{s+100}:{s+400}-{s+520}:{s+900}-{s+1050}:{st}"
        for i, (s, st) in enumerate(zip(starts, strands))
    ]
    inc_cnt = rng.integers(0, 120, size=n_events)
    exc_cnt = rng.integers(0, 120, size=n_events)

    df_rmats_pl = pl.DataFrame(
        {
            "gene_id": ev_gene_ids,
            "geneSymbol": ev_symbols,
            "event_type": ev_types.tolist(),
            "delta_psi": dpsi,
            "as_pvalue": as_p,
            "as_fdr": as_fdr,
            "coordinates": coords,
            "strand": strands.tolist(),
            "inc_counts": inc_cnt,
            "exc_counts": exc_cnt,
            "inc_level_1": ["0.45,0.48,0.46,0.47"] * n_events,
            "inc_level_2": ["0.62,0.65,0.61,0.64"] * n_events,
        }
    )

    df_deg_pd = df_deg_pl.to_pandas()
    df_rmats_pd = df_rmats_pl.to_pandas()
    return df_deg_pl, df_rmats_pl, df_deg_pd, df_rmats_pd


def run_polars_pipeline(df_deg: pl.DataFrame, df_rmats: pl.DataFrame) -> tuple[pl.DataFrame, pl.DataFrame]:
    merged = merge_deg_and_rmats(
        df_deg,
        df_rmats,
        delta_psi_cutoff=0.10,
        as_fdr_cutoff=0.05,
        deduplicate_genes=True,
        filter_noise=False,
    )
    # Coverage-powered multi-event candidate + background partitioning (as in report_exporter.py)
    cand_mask = (pl.col("delta_psi").abs() >= 0.01) & (pl.col("as_fdr") <= 0.20)
    df_cand = df_rmats.filter(cand_mask)
    df_bg = (
        df_rmats.filter(~cand_mask & ((pl.col("inc_counts") + pl.col("exc_counts")) >= 30))
        .with_columns(pl.col("delta_psi").abs().alias("_abs_dpsi"))
        .sort(["as_fdr", "_abs_dpsi"], descending=[False, True])
        .unique(subset=["gene_id"], keep="first", maintain_order=True)
        .drop("_abs_dpsi")
    )
    volcano_df = pl.concat([df_cand, df_bg], how="vertical_relaxed")
    return merged, volcano_df


def run_pandas_equivalent(df_deg: pd.DataFrame, df_rmats: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    deg = df_deg.copy()
    rmats = df_rmats.copy()

    # 1. Regex Ensembl version stripping & symbol normalization
    ens_pat = r"^((?:ENS[A-Z]*\d+|MGP_[A-Za-z0-9_]+|FBgn\d+|WBGene\d+|Y[A-P][LR]\d+[CW](?:-[A-Z])?|AT[1-5CM]G\d+))\.\d+$"
    deg["_join_key"] = deg["gene_id"].astype(str).str.strip().str.replace(ens_pat, r"\1", regex=True).str.upper()
    rmats["_join_key"] = rmats["gene_id"].astype(str).str.strip().str.replace(ens_pat, r"\1", regex=True).str.upper()

    # 2. Primary-event deduplication per gene (sort by as_fdr asc, |delta_psi| desc)
    rmats["_abs_dpsi"] = rmats["delta_psi"].abs()
    rmats["_dedup_key"] = np.where(
        rmats["geneSymbol"].isna() | rmats["geneSymbol"].isin(["", "NA", "nan", "None"]),
        rmats["_join_key"],
        rmats["geneSymbol"].astype(str).str.strip().str.upper(),
    )
    rmats_dedup = (
        rmats.sort_values(["as_fdr", "_abs_dpsi"], ascending=[True, False], kind="mergesort")
        .drop_duplicates(subset=["_dedup_key"], keep="first")
        .drop(columns=["_abs_dpsi", "_dedup_key"])
    )

    # 3. Full outer join + coalescing
    merged = pd.merge(deg, rmats_dedup, on="_join_key", how="outer", suffixes=("", "_rmats"))
    merged["gene_id"] = merged["gene_id"].fillna(merged["gene_id_rmats"])
    deg_sym_invalid = (
        merged["geneSymbol"].isna()
        | merged["geneSymbol"].isin(["", "NA", "nan", "None"])
        | (merged["geneSymbol"] == merged["gene_id"])
    )
    merged["geneSymbol"] = np.where(
        ~deg_sym_invalid,
        merged["geneSymbol"],
        merged["geneSymbol_rmats"].fillna(merged["gene_id"]),
    )
    merged["log2FoldChange"] = merged["log2FoldChange"].fillna(0.0)
    merged["deg_pvalue"] = merged["deg_pvalue"].fillna(1.0)
    merged["deg_fdr"] = merged["deg_fdr"].fillna(1.0)
    merged["delta_psi"] = merged["delta_psi"].fillna(0.0)
    merged["as_pvalue"] = merged["as_pvalue"].fillna(1.0)
    merged["as_fdr"] = merged["as_fdr"].fillna(1.0)
    merged["event_type"] = merged["event_type"].fillna("None")
    merged["coordinates"] = merged["coordinates"].fillna("N/A")
    merged["inc_counts"] = merged["inc_counts"].fillna(0).astype(int)
    merged["exc_counts"] = merged["exc_counts"].fillna(0).astype(int)

    # 4. Volcano classification
    merged["splicing_status"] = np.select(
        [
            (merged["delta_psi"] >= 0.10) & (merged["as_fdr"] <= 0.05),
            (merged["delta_psi"] <= -0.10) & (merged["as_fdr"] <= 0.05),
        ],
        ["Inclusion", "Exclusion"],
        default="Non-Significant",
    )
    drop_cols = [c for c in merged.columns if c.endswith("_rmats") or c == "_join_key"]
    merged = merged.drop(columns=drop_cols)

    # 5. Coverage-powered multi-event candidate + background partitioning
    cand_mask = (rmats["delta_psi"].abs() >= 0.01) & (rmats["as_fdr"] <= 0.20)
    df_cand = rmats.loc[cand_mask].drop(columns=["_join_key", "_abs_dpsi", "_dedup_key"], errors="ignore")
    df_bg = (
        rmats.loc[~cand_mask & ((rmats["inc_counts"] + rmats["exc_counts"]) >= 30)]
        .sort_values(["as_fdr", "_abs_dpsi"], ascending=[True, False], kind="mergesort")
        .drop_duplicates(subset=["gene_id"], keep="first")
        .drop(columns=["_join_key", "_abs_dpsi", "_dedup_key"], errors="ignore")
    )
    volcano_df = pd.concat([df_cand, df_bg], ignore_index=True)
    return merged, volcano_df


def main():
    parser = argparse.ArgumentParser(description="Benchmark Polars vs. Pandas for GenSplice-Agent")
    parser.add_argument("--genes", type=int, default=25_000)
    parser.add_argument("--events", type=int, default=150_000)
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--json-out", type=str, default=None)
    args = parser.parse_args()

    df_deg_pl, df_rmats_pl, df_deg_pd, df_rmats_pd = build_synthetic_genome_wide_tables(
        n_genes=args.genes, n_events=args.events
    )

    # Measure in-memory table footprints (Arrow columnar buffers vs Pandas Python-object/NumPy blocks)
    pl_input_mb = (df_deg_pl.estimated_size() + df_rmats_pl.estimated_size()) / (1024 * 1024)
    pd_input_mb = (
        df_deg_pd.memory_usage(deep=True).sum() + df_rmats_pd.memory_usage(deep=True).sum()
    ) / (1024 * 1024)

    # Warmup
    m_pl, v_pl = run_polars_pipeline(df_deg_pl, df_rmats_pl)
    m_pd, v_pd = run_pandas_equivalent(df_deg_pd, df_rmats_pd)

    pl_total_mb = (
        df_deg_pl.estimated_size()
        + df_rmats_pl.estimated_size()
        + m_pl.estimated_size()
        + v_pl.estimated_size()
    ) / (1024 * 1024)
    pd_total_mb = (
        df_deg_pd.memory_usage(deep=True).sum()
        + df_rmats_pd.memory_usage(deep=True).sum()
        + m_pd.memory_usage(deep=True).sum()
        + v_pd.memory_usage(deep=True).sum()
    ) / (1024 * 1024)

    # Sanity check equivalence of output dimensions
    assert m_pl.height == len(m_pd), f"Row mismatch: Polars={m_pl.height} vs Pandas={len(m_pd)}"

    pl_times_ms = []
    pd_times_ms = []

    for _ in range(args.repeats):
        gc.collect()
        t0 = time.perf_counter()
        run_polars_pipeline(df_deg_pl, df_rmats_pl)
        pl_times_ms.append((time.perf_counter() - t0) * 1000.0)

        gc.collect()
        t1 = time.perf_counter()
        run_pandas_equivalent(df_deg_pd, df_rmats_pd)
        pd_times_ms.append((time.perf_counter() - t1) * 1000.0)

    pl_med = statistics.median(pl_times_ms)
    pd_med = statistics.median(pd_times_ms)
    speedup = pd_med / pl_med
    mem_reduction_pct = (1.0 - (pl_total_mb / pd_total_mb)) * 100.0

    # End-to-end disk TSV/CSV ingestion + filtering + join + partitioning benchmark
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_p = Path(tmpdir)
        deg_csv = tmp_p / "deg_result.csv"
        df_deg_pd.rename(columns={"deg_pvalue": "pvalue", "deg_fdr": "padj"}).to_csv(deg_csv, index=False)

        rng = np.random.default_rng(42)
        per_class = args.events // 5
        for cls_idx, ev_cls in enumerate(["SE", "RI", "A5SS", "A3SS", "MXE"]):
            sl = slice(cls_idx * per_class, (cls_idx + 1) * per_class)
            sub = df_rmats_pd.iloc[sl]
            n_sub = len(sub)
            s0 = rng.integers(10_000, 50_000_000, size=n_sub)
            rmats_raw = pd.DataFrame(
                {
                    "ID": np.arange(1, n_sub + 1),
                    "GeneID": sub["gene_id"].to_numpy(),
                    "geneSymbol": sub["geneSymbol"].to_numpy(),
                    "chr": [f"chr{(i % 22) + 1}" for i in range(n_sub)],
                    "strand": sub["strand"].to_numpy(),
                    "exonStart_0base": s0 + 400,
                    "exonEnd": s0 + 520,
                    "upstreamES": s0,
                    "upstreamEE": s0 + 100,
                    "downstreamES": s0 + 900,
                    "downstreamEE": s0 + 1050,
                    "IJC_SAMPLE_1": ["15,18,14,16"] * n_sub,
                    "SJC_SAMPLE_1": ["12,10,14,11"] * n_sub,
                    "IJC_SAMPLE_2": ["28,31,26,29"] * n_sub,
                    "SJC_SAMPLE_2": ["6,8,5,7"] * n_sub,
                    "PValue": sub["as_pvalue"].to_numpy(),
                    "FDR": sub["as_fdr"].to_numpy(),
                    "IncLevel1": sub["inc_level_1"].to_numpy(),
                    "IncLevel2": sub["inc_level_2"].to_numpy(),
                    "IncLevelDifference": (-sub["delta_psi"]).to_numpy(),
                }
            )
            if ev_cls == "MXE":
                rmats_raw["1stExonStart_0base"] = s0 + 300
                rmats_raw["1stExonEnd"] = s0 + 410
                rmats_raw["2ndExonStart_0base"] = s0 + 550
                rmats_raw["2ndExonEnd"] = s0 + 670
            elif ev_cls in ("A5SS", "A3SS"):
                rmats_raw["longExonStart_0base"] = s0 + 300
                rmats_raw["longExonEnd"] = s0 + 520
                rmats_raw["shortES"] = s0 + 300
                rmats_raw["shortEE"] = s0 + 430
                rmats_raw["flankingES"] = s0 + 900
                rmats_raw["flankingEE"] = s0 + 1050
            elif ev_cls == "RI":
                rmats_raw["riExonStart_0base"] = s0
                rmats_raw["riExonEnd"] = s0 + 1050
            rmats_raw.to_csv(tmp_p / f"{ev_cls}.MATS.JC.txt", sep="\t", index=False)

        def _e2e_polars():
            d_pl = load_deg_data(str(deg_csv), filter_noise=False)
            r_pl = load_rmats_data(str(tmp_p), min_junction_reads=10, filter_noise=False)
            return run_polars_pipeline(d_pl, r_pl)

        def _e2e_pandas():
            d_pd = pd.read_csv(deg_csv).rename(columns={"pvalue": "deg_pvalue", "padj": "deg_fdr"})
            frames = []
            for ev_cls in ["SE", "RI", "A5SS", "A3SS", "MXE"]:
                df_f = pd.read_csv(tmp_p / f"{ev_cls}.MATS.JC.txt", sep="\t", dtype={"chr": str, "GeneID": str, "geneSymbol": str, "strand": str})
                for col_s in ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2"]:
                    df_f[f"_{col_s}_sum"] = (
                        df_f[col_s]
                        .astype(str)
                        .str.split(",", expand=True)
                        .apply(pd.to_numeric, errors="coerce")
                        .fillna(0)
                        .sum(axis=1)
                    )
                df_f["inc_counts"] = df_f["_IJC_SAMPLE_1_sum"] + df_f["_IJC_SAMPLE_2_sum"]
                df_f["exc_counts"] = df_f["_SJC_SAMPLE_1_sum"] + df_f["_SJC_SAMPLE_2_sum"]
                df_f = df_f.loc[(df_f["inc_counts"] + df_f["exc_counts"]) >= 10].copy()
                df_f["event_type"] = ev_cls
                df_f["delta_psi"] = -df_f["IncLevelDifference"].astype(float)
                df_f["coordinates"] = (
                    df_f["chr"].astype(str)
                    + ":"
                    + df_f["upstreamES"].astype(str)
                    + "-"
                    + df_f["upstreamEE"].astype(str)
                    + ":"
                    + df_f["exonStart_0base"].astype(str)
                    + "-"
                    + df_f["exonEnd"].astype(str)
                    + ":"
                    + df_f["downstreamES"].astype(str)
                    + "-"
                    + df_f["downstreamEE"].astype(str)
                    + ":"
                    + df_f["strand"].astype(str)
                )
                df_f = df_f.rename(
                    columns={
                        "GeneID": "gene_id",
                        "PValue": "as_pvalue",
                        "FDR": "as_fdr",
                        "IncLevel1": "inc_level_1",
                        "IncLevel2": "inc_level_2",
                    }
                )
                frames.append(
                    df_f[
                        [
                            "gene_id",
                            "geneSymbol",
                            "event_type",
                            "delta_psi",
                            "as_pvalue",
                            "as_fdr",
                            "coordinates",
                            "strand",
                            "inc_counts",
                            "exc_counts",
                            "inc_level_1",
                            "inc_level_2",
                        ]
                    ]
                )
            r_pd = pd.concat(frames, ignore_index=True)
            return run_pandas_equivalent(d_pd, r_pd)

        # Warmup E2E
        _e2e_polars()
        _e2e_pandas()

        e2e_pl_ms = []
        e2e_pd_ms = []
        for _ in range(min(args.repeats, 5)):
            gc.collect()
            t0 = time.perf_counter()
            _e2e_polars()
            e2e_pl_ms.append((time.perf_counter() - t0) * 1000.0)

            gc.collect()
            t1 = time.perf_counter()
            _e2e_pandas()
            e2e_pd_ms.append((time.perf_counter() - t1) * 1000.0)

    e2e_pl_med = statistics.median(e2e_pl_ms)
    e2e_pd_med = statistics.median(e2e_pd_ms)

    summary = {
        "platform": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "cpu_cores": os.cpu_count(),
        "python_version": platform.python_version(),
        "polars_version": pl.__version__,
        "pandas_version": pd.__version__,
        "workload": {
            "expressed_genes": args.genes,
            "splicing_events": args.events,
            "repeats": args.repeats,
        },
        "end_to_end_tsv_load_merge_partition_ms": {
            "polars_median_ms": round(e2e_pl_med, 2),
            "pandas_median_ms": round(e2e_pd_med, 2),
            "speedup_x": round(e2e_pd_med / e2e_pl_med, 2),
        },
        "in_memory_join_dedup_partition_ms": {
            "polars_median_ms": round(pl_med, 2),
            "polars_iqr_ms": round(
                np.percentile(pl_times_ms, 75) - np.percentile(pl_times_ms, 25), 2
            ),
            "pandas_median_ms": round(pd_med, 2),
            "pandas_iqr_ms": round(
                np.percentile(pd_times_ms, 75) - np.percentile(pd_times_ms, 25), 2
            ),
            "speedup_x": round(speedup, 2),
        },
        "memory_mb": {
            "polars_input_mb": round(pl_input_mb, 2),
            "pandas_input_mb": round(pd_input_mb, 2),
            "polars_working_set_mb": round(pl_total_mb, 2),
            "pandas_working_set_mb": round(pd_total_mb, 2),
            "memory_reduction_pct": round(mem_reduction_pct, 1),
        },
    }

    if args.json_out:
        out_p = Path(args.json_out)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
