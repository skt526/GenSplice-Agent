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
_GMT_DICT_CACHE = {}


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


def load_gmt_dict(gmt_source) -> dict[str, set[str]]:
    """
    Parses a GMT file path or dict into {term: set_of_uppercase_gene_symbols}.
    """
    if isinstance(gmt_source, dict):
        return {
            str(k): {str(g).strip().upper() for g in v if g and str(g).strip()}
            for k, v in gmt_source.items()
        }
    if not isinstance(gmt_source, str) or not os.path.exists(gmt_source):
        return {}
    if gmt_source in _GMT_DICT_CACHE:
        return _GMT_DICT_CACHE[gmt_source]

    gmt_map: dict[str, set[str]] = {}
    try:
        with open(gmt_source, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 3:
                    term = parts[0].strip()
                    genes = {g.strip().upper() for g in parts[2:] if g and g.strip()}
                    if term and genes:
                        gmt_map[term] = genes
    except Exception:
        return {}

    _GMT_DICT_CACHE[gmt_source] = gmt_map
    return gmt_map


def fetch_enrichment(
    gene_list: list[str],
    gene_sets: list[str] | str | dict,
    top_n: int = 10,
    local_gmt_path: str = None,
    background: int | list[str] | set[str] | None = None,
    candidate_universe: list[str] | set[str] | None = None
) -> pd.DataFrame:
    """
    Fetches real enrichment results for a list of gene symbols from specified gene_sets via gseapy.
    Prioritizes local offline GMT files if specified or found locally on disk, ensuring 100% offline execution.
    Supports empirical expressed gene universe sizing (`background`) and slider-candidate gene annotation
    (`Candidate_Genes`) so interactive threshold loosening accurately counts newly entering pathway hits.
    If the API is offline and no local GMT is provided, returns an empty DataFrame without fabricating fake data.
    """
    clean_genes = [str(g).strip().upper() for g in gene_list if g and str(g).strip() and str(g).upper() != "NAN"]
    clean_genes = sorted(list(set(clean_genes)))

    cand_set = set(clean_genes)
    if candidate_universe:
        cand_set.update(
            str(g).strip().upper()
            for g in candidate_universe
            if g and str(g).strip() and str(g).upper() != "NAN"
        )
    cand_tuple = tuple(sorted(cand_set))

    empty_df = pd.DataFrame(
        columns=["Term", "Overlap", "P-value", "Adjusted P-value", "Combined Score", "Genes", "Candidate_Genes", "Gene_set", "log_p"]
    )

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
    elif isinstance(gene_sets, list) and len(gene_sets) == 1 and os.path.exists(str(gene_sets[0])):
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

    bg_cache_token = (
        int(background) if isinstance(background, (int, np.integer))
        else (tuple(sorted(str(x).upper() for x in background)) if isinstance(background, (list, set, tuple)) else 20000)
    )
    cache_key = (tuple(clean_genes), str(resolved_gene_sets), top_n, is_offline_gmt, bg_cache_token, cand_tuple)
    if cache_key in _ENRICHMENT_CACHE:
        return _ENRICHMENT_CACHE[cache_key]

    try:
        import gseapy as gp
        gmt_dict = load_gmt_dict(resolved_gene_sets) if is_offline_gmt else {}
        if is_offline_gmt:
            if background is None:
                bg_param = 20000
            elif isinstance(background, (int, np.integer)):
                all_gmt_genes = set()
                for gs in gmt_dict.values():
                    all_gmt_genes.update(gs)
                bg_param = max(int(background), len(all_gmt_genes), len(clean_genes), 1)
            else:
                bg_param = sorted({str(g).strip().upper() for g in background if g and str(g).strip()})

            enr = gp.enrich(
                gene_list=clean_genes,
                gene_sets=resolved_gene_sets,
                background=bg_param,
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
            df_res = df_res.copy()
            df_res["P-value"] = pd.to_numeric(df_res["P-value"], errors="coerce").fillna(1.0)
            df_res["Adjusted P-value"] = pd.to_numeric(df_res["Adjusted P-value"], errors="coerce").fillna(1.0)
            df_res["log_p"] = -np.log10(df_res["P-value"].replace(0, 1e-15))
            df_res = df_res.sort_values(by="P-value", ascending=True).head(top_n).copy()

            # Populate Candidate_Genes across the full slider-reachable candidate pool
            extra_candidates = cand_set - set(clean_genes)
            online_cand_map: dict[str, set[str]] = {}
            if not is_offline_gmt and extra_candidates:
                try:
                    enr_cand = gp.enrichr(
                        gene_list=list(cand_tuple),
                        gene_sets=resolved_gene_sets,
                        outdir=None,
                        no_plot=True
                    )
                    if enr_cand.results is not None and not enr_cand.results.empty:
                        for _, crow in enr_cand.results.iterrows():
                            cterm = str(crow.get("Term", ""))
                            cgenes = {
                                g.strip().upper()
                                for g in str(crow.get("Genes", "")).split(";")
                                if g.strip()
                            }
                            if cterm:
                                online_cand_map[cterm] = cgenes
                except Exception:
                    online_cand_map = {}

            cand_genes_col = []
            for _, r in df_res.iterrows():
                term = str(r.get("Term", ""))
                base_hits = {
                    g.strip().upper()
                    for g in str(r.get("Genes", "")).split(";")
                    if g.strip()
                }
                if is_offline_gmt and term in gmt_dict:
                    full_hits = sorted((gmt_dict[term] & cand_set) | base_hits)
                elif term in online_cand_map:
                    full_hits = sorted((online_cand_map[term] & cand_set) | base_hits)
                else:
                    full_hits = sorted(base_hits)
                cand_genes_col.append(";".join(full_hits))

            df_res["Candidate_Genes"] = cand_genes_col
            _ENRICHMENT_CACHE[cache_key] = df_res
            return df_res
    except ImportError:
        print("  [Warning] gseapy is not installed. Genuine enrichment analysis unavailable.")
    except Exception as e:
        print(f"  [Warning] Enrichment query failed ({e}). If running offline, provide a local GMT file.")

    _ENRICHMENT_CACHE[cache_key] = empty_df
    return empty_df
