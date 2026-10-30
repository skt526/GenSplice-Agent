"""
GenSplice-Agent GO Term & KEGG Pathway Enrichment Module
Provides offline local GMT enrichment (ORA) or dynamic Enrichr analysis via gseapy.
Enforces strict scientific data integrity: NO synthetic or mock enrichment data.
"""

import os
import glob
import pandas as pd
import numpy as np

# Cache dict to prevent redundant calculations/API calls
_ENRICHMENT_CACHE = {}

def find_local_gmt_file(keyword: str) -> str | None:
    """
    Searches for local GMT files matching keyword (e.g. 'GO', 'KEGG')
    in inputs/genesets/, inputs/, references/, or project root.
    """
    for search_dir in ["inputs/genesets", "inputs", "references", "."]:
        if os.path.exists(search_dir):
            for f in glob.glob(os.path.join(search_dir, "*.gmt")):
                base = os.path.basename(f).upper()
                if keyword.upper() in base:
                    return f
    return None

def fetch_enrichment(
    gene_list: list[str],
    gene_sets: list[str] | str,
    top_n: int = 10,
    local_gmt_path: str = None
) -> pd.DataFrame:
    """
    Fetches real enrichment results for a list of gene symbols from specified gene_sets via gseapy.
    Prioritizes local offline GMT files if specified or found locally on disk, ensuring 100% offline execution.
    If the API is offline and no local GMT is provided, returns an empty DataFrame without fabricating fake data.
    """
    clean_genes = [str(g).strip().upper() for g in gene_list if g and str(g).strip() and str(g).upper() != "NAN"]
    clean_genes = sorted(list(set(clean_genes)))

    empty_df = pd.DataFrame(columns=["Term", "Overlap", "P-value", "Adjusted P-value", "Combined Score", "Genes", "Gene_set", "log_p"])

    if not clean_genes:
        return empty_df

    # Resolve gene_sets: check if local GMT path is explicitly provided or auto-discovered on disk
    resolved_gene_sets = gene_sets
    is_offline_gmt = False
    if local_gmt_path and os.path.exists(local_gmt_path):
        resolved_gene_sets = local_gmt_path
        is_offline_gmt = True
    elif isinstance(gene_sets, dict):
        resolved_gene_sets = gene_sets
        is_offline_gmt = True
    elif isinstance(gene_sets, list) and len(gene_sets) == 1 and os.path.exists(gene_sets[0]):
        resolved_gene_sets = gene_sets[0]
        is_offline_gmt = True
    elif isinstance(gene_sets, str) and os.path.exists(gene_sets):
        resolved_gene_sets = gene_sets
        is_offline_gmt = True
    else:
        gs_upper = str(gene_sets).upper()
        auto_gmt = None
        if "GO" in gs_upper:
            auto_gmt = find_local_gmt_file("GO")
        elif "KEGG" in gs_upper:
            auto_gmt = find_local_gmt_file("KEGG")
        if auto_gmt and os.path.exists(auto_gmt):
            resolved_gene_sets = auto_gmt
            is_offline_gmt = True

    cache_key = (tuple(clean_genes), str(resolved_gene_sets), top_n, is_offline_gmt)
    if cache_key in _ENRICHMENT_CACHE:
        return _ENRICHMENT_CACHE[cache_key]

    try:
        import gseapy as gp
        if is_offline_gmt:
            enr = gp.enrich(
                gene_list=clean_genes,
                gene_sets=resolved_gene_sets,
                background=20000,
                outdir=None,
                no_plot=True
            )
        else:
            enr = gp.enrichr(
                gene_list=clean_genes,
                gene_sets=resolved_gene_sets,
                outdir=None,
                no_plot=True
            )
        df_res = enr.results
        if df_res is not None and not df_res.empty:
            df_res["P-value"] = pd.to_numeric(df_res["P-value"], errors="coerce").fillna(1.0)
            df_res["Adjusted P-value"] = pd.to_numeric(df_res["Adjusted P-value"], errors="coerce").fillna(1.0)
            df_res["log_p"] = -np.log10(df_res["P-value"].replace(0, 1e-15))
            df_res = df_res.sort_values(by="P-value", ascending=True).head(top_n)
            _ENRICHMENT_CACHE[cache_key] = df_res
            return df_res
    except ImportError:
        print("  [Warning] gseapy is not installed. Genuine enrichment analysis unavailable.")
    except Exception as e:
        print(f"  [Warning] Enrichment query failed ({e}). If running offline, provide a local GMT file.")

    _ENRICHMENT_CACHE[cache_key] = empty_df
    return empty_df
