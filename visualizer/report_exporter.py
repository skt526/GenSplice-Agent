"""
GenSplice-Agent Standalone HTML Exporter Module
Light Mode interactive HTML report with:
- Dedicated Alternative Splicing Volcano Plot & Target Selector (ΔPSI vs -log₁₀ FDR)
- Splicing Direction Classification (Inclusion Favored, Exclusion Favored, Non-Significant Background)
- Real-Time Dynamic Sliders (ΔPSI effect size & rMATS FDR significance)
- Synchronized NCBI Gene Explorer, Isoform Annotation Matrix, Sashimi Plot, and Replicate Profile
- GO Term & KEGG Pathway Enrichment Charts & Tables focused on Significant Splicing Targets
"""

import os
import json
import math
import inspect
import urllib.parse
import polars as pl
import plotly.graph_objects as go
from visualizer.as_volcano_plot import build_as_volcano_plot
from core.merger import get_splicing_kpis
from core.enrichment import fetch_enrichment
from core.isoform_annotator import annotate_isoform_events
from visualizer.exon_structure import plot_exon_structure, resolve_gene_exon_coords

def _safe_json_for_script(obj) -> str:
    """Serializes obj to JSON safe for embedding inside HTML <script> tags."""
    return json.dumps(obj).replace("</", "<\\/")


def _parse_replicate_values(val_str, val_type=float):
    """
    Parses comma-separated numeric string from rMATS (e.g. '0.85,NA,0.86') into a list,
    preserving 'NA' / empty tokens positionally as None so sample indices never shift.
    """
    if val_str is None:
        return []
    raw = str(val_str).replace('"', '').replace("'", "").strip()
    if raw == "" or raw.upper() in ["NONE", "NULL"]:
        return []
    res = []
    for x in raw.split(","):
        x = x.strip()
        if not x or x.upper() in ["NA", "NAN", "NONE", "NULL"]:
            res.append(None)
            continue
        try:
            v = val_type(x)
            if val_type == float:
                res.append(round(v, 4) if math.isfinite(v) else None)
            else:
                res.append(int(v))
        except (ValueError, TypeError):
            res.append(None)
    return res

def export_html_report(
    df_merged: pl.DataFrame,
    output_html_path: str = "outputs/gensplice_report.html",
    ai_insights: str = None,
    log2fc_cutoff: float = 1.0,
    delta_psi_cutoff: float = 0.1,
    deg_fdr_cutoff: float = 0.05,
    as_fdr_cutoff: float = 0.05,
    df_all_events: pl.DataFrame = None,
    fasta_path: str = None,
    gtf_path: str = None,
    organism: str = "Homo sapiens",
    ncbi_email: str = "skt526@gmail.com",
    pipeline_metadata: dict = None,
    background_size: int = None
) -> str:
    """
    Exports a self-contained Light Mode interactive HTML report with an Alternative Splicing Volcano Plot
    and downstream functional validation workflows.
    """
    os.makedirs(os.path.dirname(output_html_path) or ".", exist_ok=True)
    meta_info = dict(pipeline_metadata or {})

    # Determine DEG statistical engine provenance & expressed gene universe
    deg_engine_label = meta_info.get("deg_engine")
    if not deg_engine_label and df_merged is not None and "stat_engine" in df_merged.columns:
        non_null_engines = [
            str(x).strip() for x in df_merged["stat_engine"].drop_nulls().unique().to_list()
            if str(x).strip() and str(x).strip().lower() != "none"
        ]
        if non_null_engines:
            deg_engine_label = non_null_engines[0]
    if not deg_engine_label:
        deg_engine_label = "External / Pre-computed DEG Table"

    rmats_mode_label = str(meta_info.get("rmats_mode", "rMATS-turbo (JC, ΔPSI = Treatment − Control)"))
    expressed_gene_count = 0
    if df_merged is not None and df_merged.height > 0:
        if "gene_id" in df_merged.columns:
            expressed_gene_count = int(df_merged["gene_id"].drop_nulls().n_unique())
        else:
            expressed_gene_count = int(df_merged.height)

    if background_size is not None and int(background_size) > 0:
        enrichment_bg_size = int(background_size)
        bg_source_desc = f"N = {enrichment_bg_size:,} (configured universe)"
    elif expressed_gene_count >= 1000:
        enrichment_bg_size = expressed_gene_count
        bg_source_desc = f"N = {enrichment_bg_size:,} expressed genes"
    else:
        enrichment_bg_size = 20000
        bg_source_desc = "N = 20,000 coding genes"

    tool_versions_map = meta_info.get("tool_versions") or {}
    tool_ver_summary = " • ".join(f"{k}: {v}" for k, v in tool_versions_map.items() if v)
    ncbi_email_clean = (str(ncbi_email).strip() if ncbi_email else "skt526@gmail.com") or "skt526@gmail.com"
    ncbi_email_encoded = urllib.parse.quote(ncbi_email_clean, safe="")

    if df_all_events is None:
        df_all_events = df_merged

    # 1. Filter for alternative splicing records
    if "event_type" in df_merged.columns:
        df_splicing_events = df_merged.filter(
            pl.col("event_type").is_not_null() & (pl.col("event_type") != "None")
        )
        if df_splicing_events.height == 0:
            df_splicing_events = df_merged
    else:
        df_splicing_events = df_merged

    # 3. KPI metrics for Alternative Splicing Volcano Plot (calculated on 100% full dataset)
    kpis = get_splicing_kpis(df_splicing_events, delta_psi_cutoff=delta_psi_cutoff, fdr_cutoff=as_fdr_cutoff)

    # 3b. Natural Biological & Coverage-Power Partitioning for Volcano Plot & Interactive Payload
    # 1. Target Exploration Candidates: Statistically plausible targets across interactive slider bounds
    #    (FDR <= max(0.20, as_fdr_cutoff) AND |dPSI| >= min(0.01, delta_psi_cutoff))
    #    -> 100% full multi-event preservation (all isoforms/events kept without any loss)
    cand_fdr_bound = max(0.20, float(as_fdr_cutoff))
    cand_psi_bound = min(0.01, float(delta_psi_cutoff))
    is_candidate = (pl.col("as_fdr") <= cand_fdr_bound) & (pl.col("delta_psi").abs() >= cand_psi_bound)
    df_candidates = df_splicing_events.filter(is_candidate)

    # 2. Invariant Baseline Background: Events outside exploration zone (~is_candidate)
    #    Naturally filtered using biological criteria instead of an artificial random sample:
    #    Criterion A (Statistical Power / High Confidence): Total junction reads >= 30 across replicates
    #    Criterion B (Gene-level Baseline): Primary representative event per gene (deduplicated by geneSymbol)
    df_background_raw = df_splicing_events.filter(~is_candidate)
    if df_background_raw.height > 0:
        # Criterion A: Minimum read coverage power for reliable invariant baseline
        has_counts = ("inc_counts" in df_background_raw.columns) and ("exc_counts" in df_background_raw.columns)
        if has_counts:
            df_bg_powered = df_background_raw.filter((pl.col("inc_counts") + pl.col("exc_counts")) >= 30)
            if df_bg_powered.height < 500:
                # Fallback to >= 15 if coverage is generally low across the library
                df_bg_powered = df_background_raw.filter((pl.col("inc_counts") + pl.col("exc_counts")) >= 15)
        else:
            df_bg_powered = df_background_raw

        # Criterion B: Gene-level primary representative event for clean baseline reference
        if "geneSymbol" in df_bg_powered.columns and df_bg_powered.height > 0:
            df_bg_filtered = (
                df_bg_powered
                .with_columns(pl.col("delta_psi").abs().alias("abs_dpsi"))
                .sort(["as_fdr", "abs_dpsi"], descending=[False, True])
                .unique(subset=["geneSymbol"], keep="first", maintain_order=True)
                .drop("abs_dpsi")
            )
        else:
            df_bg_filtered = df_bg_powered
    else:
        df_bg_filtered = df_background_raw

    df_volcano_events = pl.concat([df_candidates, df_bg_filtered], how="diagonal")

    # 2. Build Alternative Splicing Volcano Plot using optimized event dataset
    fig_volcano = build_as_volcano_plot(
        df_splicing=df_volcano_events,
        delta_psi_cutoff=delta_psi_cutoff,
        fdr_cutoff=as_fdr_cutoff
    )
    volcano_html = fig_volcano.to_html(full_html=False, include_plotlyjs="cdn", div_id="plotly-as-volcano-div")

    # 4. Identify initial top significant splicing target for Visual Exon-Intron Sashimi Plot
    top_gene_symbol = ""
    top_coords = "N/A"
    top_event = "N/A"
    top_delta_psi = 0.0
    top_inc_counts = 0
    top_exc_counts = 0

    # Look for significant events first (|dPSI| >= cutoff and as_fdr <= cutoff), tie-breaking by |delta_psi|
    sig_events = (
        df_splicing_events
        .filter((pl.col("delta_psi").abs() >= delta_psi_cutoff) & (pl.col("as_fdr") <= as_fdr_cutoff))
        .with_columns(pl.col("delta_psi").abs().alias("_abs_dpsi"))
        .sort(["as_fdr", "_abs_dpsi"], descending=[False, True])
        .drop("_abs_dpsi")
    )

    if sig_events.height > 0:
        row0 = sig_events.to_dicts()[0]
        top_gene_symbol = row0.get("geneSymbol") or ""
        top_coords = row0.get("coordinates") or "N/A"
        top_event = row0.get("event_type") or "SE"
        top_strand = row0.get("strand")
        top_delta_psi = float(row0.get("delta_psi", 0.0) if row0.get("delta_psi") is not None else 0.0)
        top_inc_counts = int(row0.get("inc_counts", 0) if row0.get("inc_counts") is not None else 0)
        top_exc_counts = int(row0.get("exc_counts", 0) if row0.get("exc_counts") is not None else 0)

        fig_sashimi = plot_exon_structure(
            gene_symbol=top_gene_symbol,
            event_type=top_event,
            coordinates=top_coords,
            inc_counts=top_inc_counts,
            exc_counts=top_exc_counts,
            delta_psi=top_delta_psi,
            strand=top_strand
        )
        sashimi_html = fig_sashimi.to_html(full_html=False, include_plotlyjs=False, div_id="plotly-sashimi-div")
        sashimi_title_text = f"<b>{top_gene_symbol} Exon Structure & Splicing Sashimi Plot</b> ({top_event} | ΔPSI = {top_delta_psi:+.2f})"
    else:
        # Informative zero-state sashimi canvas when no genes meet cutoff
        fig_sashimi = go.Figure()
        fig_sashimi.add_annotation(
            text=f"<b>No alternative splicing targets meet current significance cutoffs (|ΔPSI| ≥ {delta_psi_cutoff:.2f}, FDR ≤ {as_fdr_cutoff:.3f})</b><br><span style='color:#64748B;'>Adjust ΔPSI or FDR cutoff sliders in the control panel to identify candidate splicing events</span>",
            xref="paper", yref="paper", x=0.5, y=0.5, showarrow=False,
            font=dict(size=14, color="#64748B")
        )
        fig_sashimi.update_layout(
            template="plotly_white", paper_bgcolor="#FFFFFF", plot_bgcolor="#F8FAFC",
            xaxis=dict(showgrid=False, showticklabels=False), yaxis=dict(showgrid=False, showticklabels=False),
            height=260
        )
        sashimi_html = fig_sashimi.to_html(full_html=False, include_plotlyjs=False, div_id="plotly-sashimi-div")
        sashimi_title_text = "<b>No Alternative Splicing Targets Meeting Cutoffs</b>"

    # 5. Extract Candidate Splicing Target Genes for downstream analyses:
    #    Prioritize initial significant genes first, then extend with slider-reachable candidates up to Top 500
    max_detailed_genes = 500
    initial_sig_symbols = []
    candidate_symbols = []
    seen_syms = set()
    if sig_events.height > 0 and "geneSymbol" in sig_events.columns:
        for g in sig_events["geneSymbol"].drop_nulls().to_list():
            g_clean = g.strip()
            if g_clean and g_clean not in seen_syms:
                seen_syms.add(g_clean)
                initial_sig_symbols.append(g_clean)
                if len(candidate_symbols) < max_detailed_genes:
                    candidate_symbols.append(g_clean)

    if len(candidate_symbols) < max_detailed_genes and df_candidates.height > 0 and "geneSymbol" in df_candidates.columns:
        df_cand_sorted = (
            df_candidates
            .with_columns(pl.col("delta_psi").abs().alias("_abs_dpsi"))
            .sort(["as_fdr", "_abs_dpsi"], descending=[False, True])
        )
        for g in df_cand_sorted["geneSymbol"].drop_nulls().to_list():
            g_clean = g.strip()
            if g_clean and g_clean not in seen_syms:
                seen_syms.add(g_clean)
                candidate_symbols.append(g_clean)
                if len(candidate_symbols) >= max_detailed_genes:
                    break

    # Filter df_all_events: strictly preserve candidate splicing genes or empty state (no synthetic fallbacks)
    candidate_symbols_set = set(candidate_symbols)
    if candidate_symbols_set and "geneSymbol" in df_all_events.columns:
        target_candidates = df_all_events.filter(pl.col("geneSymbol").is_in(list(candidate_symbols_set)))
    else:
        target_candidates = df_all_events.clear()

    # Exclude non-splicing records (e.g. event_type is None or "None")
    if "event_type" in target_candidates.columns:
        target_candidates_as = target_candidates.filter(
            pl.col("event_type").is_not_null() & (pl.col("event_type") != "None")
        )
        if target_candidates_as.height > 0:
            target_candidates = target_candidates_as

    # 6. Splicing metadata map for client-side interactive Sashimi Plot re-rendering & Replicate Profiles
    sashimi_dict = {}
    sashimi_events_map = {}
    replicate_profiles_map = {}

    for r in target_candidates.iter_rows(named=True):
        sym = r.get("geneSymbol")
        if sym:
            sym_clean = sym.strip()
            sym_upper = sym_clean.upper()
            ev = r.get("event_type", "SE")
            coords = r.get("coordinates", "")
            raw_strand = r.get("strand")
            dpsi = float(r.get("delta_psi", 0.0) if r.get("delta_psi") is not None else 0.0)
            as_fdr_val = float(r.get("as_fdr", 1.0) if r.get("as_fdr") is not None else 1.0)
            as_pval_val = float(r.get("as_pvalue", 1.0) if r.get("as_pvalue") is not None else 1.0)
            c_info = resolve_gene_exon_coords(sym_clean, ev, coords, strand=raw_strand)
            inc_c = int(r.get("inc_counts", 0) if r.get("inc_counts") is not None else 0)
            exc_c = int(r.get("exc_counts", 0) if r.get("exc_counts") is not None else 0)
            entry = {
                "gene_symbol": sym_clean,
                "event_type": ev,
                "coordinates": coords if coords and coords != "N/A" else "N/A",
                "chrom": c_info["chrom"],
                "strand": c_info.get("strand", "+"),
                "delta_psi": dpsi,
                "inc_counts": inc_c,
                "exc_counts": exc_c,
                "valid": c_info.get("valid", False),
                "reason": c_info.get("reason", ""),
                "nums": c_info.get("nums", []),
                "ex1": list(c_info.get("ex1", (0, 0))),
                "ex2": list(c_info.get("ex2", (0, 0))),
                "ex3": list(c_info.get("ex3", (0, 0))),
                "ex2a": list(c_info["ex2a"]) if "ex2a" in c_info else None,
                "ex2b": list(c_info["ex2b"]) if "ex2b" in c_info else None,
                "ex_flank": list(c_info["ex_flank"]) if "ex_flank" in c_info else None,
                "ex_long": list(c_info["ex_long"]) if "ex_long" in c_info else None,
                "ex_short": list(c_info["ex_short"]) if "ex_short" in c_info else None,
                "ex_core": list(c_info["ex_core"]) if "ex_core" in c_info else None,
                "ex_ext": list(c_info["ex_ext"]) if "ex_ext" in c_info else None,
                "ri_intron": list(c_info["ri_intron"]) if "ri_intron" in c_info else None
            }
            if sym_upper not in sashimi_events_map:
                sashimi_events_map[sym_upper] = []
            ev_idx = len(sashimi_events_map[sym_upper])
            entry["event_index"] = ev_idx
            sashimi_events_map[sym_upper].append(entry)

            if sym_upper not in sashimi_dict or abs(dpsi) > abs(sashimi_dict[sym_upper].get("delta_psi", 0.0)):
                sashimi_dict[sym_clean] = entry
                sashimi_dict[sym_upper] = entry

            # Replicate profiles parsing (preserving positional None for 'NA' replicates)
            ctrl_psi = _parse_replicate_values(r.get("inc_level_1"), float)
            treat_psi = _parse_replicate_values(r.get("inc_level_2"), float)
            ctrl_ijc = _parse_replicate_values(r.get("ijc_sample_1"), int)
            ctrl_sjc = _parse_replicate_values(r.get("sjc_sample_1"), int)
            treat_ijc = _parse_replicate_values(r.get("ijc_sample_2"), int)
            treat_sjc = _parse_replicate_values(r.get("sjc_sample_2"), int)

            valid_ctrl_psi = [v for v in ctrl_psi if v is not None]
            valid_treat_psi = [v for v in treat_psi if v is not None]
            ctrl_mean = round(sum(valid_ctrl_psi) / len(valid_ctrl_psi), 4) if valid_ctrl_psi else None
            treat_mean = round(sum(valid_treat_psi) / len(valid_treat_psi), 4) if valid_treat_psi else None

            n_ctrl = max(len(ctrl_psi), len(ctrl_ijc), len(ctrl_sjc))
            ctrl_samples = []
            for i in range(n_ctrl):
                psi = ctrl_psi[i] if i < len(ctrl_psi) else None
                ijc = ctrl_ijc[i] if i < len(ctrl_ijc) else None
                sjc = ctrl_sjc[i] if i < len(ctrl_sjc) else None
                tot = (ijc + sjc) if (ijc is not None and sjc is not None) else None
                ctrl_samples.append({
                    "sample_id": f"Control_Rep{i+1}",
                    "group": "Control",
                    "psi": psi,
                    "psi_pct": round(psi * 100, 1) if psi is not None else None,
                    "ijc": ijc,
                    "sjc": sjc,
                    "total_reads": tot,
                    "diff_from_mean": round(psi - ctrl_mean, 4) if (psi is not None and ctrl_mean is not None) else None
                })

            n_treat = max(len(treat_psi), len(treat_ijc), len(treat_sjc))
            treat_samples = []
            for i in range(n_treat):
                psi = treat_psi[i] if i < len(treat_psi) else None
                ijc = treat_ijc[i] if i < len(treat_ijc) else None
                sjc = treat_sjc[i] if i < len(treat_sjc) else None
                tot = (ijc + sjc) if (ijc is not None and sjc is not None) else None
                treat_samples.append({
                    "sample_id": f"Treatment_Rep{i+1}",
                    "group": "Treatment",
                    "psi": psi,
                    "psi_pct": round(psi * 100, 1) if psi is not None else None,
                    "ijc": ijc,
                    "sjc": sjc,
                    "total_reads": tot,
                    "diff_from_mean": round(psi - treat_mean, 4) if (psi is not None and treat_mean is not None) else None
                })

            concordance = "Consistent"
            if valid_ctrl_psi and valid_treat_psi:
                if min(valid_ctrl_psi) > max(valid_treat_psi) or min(valid_treat_psi) > max(valid_ctrl_psi):
                    concordance = "100% Concordant"

            rep_entry = {
                "gene_symbol": sym_clean,
                "event_type": ev,
                "coordinates": coords,
                "delta_psi": dpsi,
                "as_fdr": as_fdr_val,
                "as_pvalue": as_pval_val,
                "ctrl_mean_psi": ctrl_mean,
                "treat_mean_psi": treat_mean,
                "concordance": concordance,
                "ctrl_samples": ctrl_samples,
                "treat_samples": treat_samples,
                "event_index": ev_idx
            }
            if sym_upper not in replicate_profiles_map:
                replicate_profiles_map[sym_upper] = []
            replicate_profiles_map[sym_upper].append(rep_entry)

    if top_gene_symbol and top_gene_symbol not in sashimi_dict:
        c_info = resolve_gene_exon_coords(top_gene_symbol, top_event, top_coords)
        entry = {
            "gene_symbol": top_gene_symbol,
            "event_type": top_event,
            "coordinates": top_coords,
            "chrom": c_info["chrom"],
            "strand": c_info.get("strand", "+"),
            "delta_psi": float(top_delta_psi),
            "inc_counts": top_inc_counts,
            "exc_counts": top_exc_counts,
            "valid": c_info.get("valid", False),
            "reason": c_info.get("reason", ""),
            "nums": c_info.get("nums", []),
            "ex1": list(c_info.get("ex1", (0, 0))),
            "ex2": list(c_info.get("ex2", (0, 0))),
            "ex3": list(c_info.get("ex3", (0, 0))),
            "ex2a": list(c_info["ex2a"]) if "ex2a" in c_info else None,
            "ex2b": list(c_info["ex2b"]) if "ex2b" in c_info else None,
            "ex_flank": list(c_info["ex_flank"]) if "ex_flank" in c_info else None,
            "ex_long": list(c_info["ex_long"]) if "ex_long" in c_info else None,
            "ex_short": list(c_info["ex_short"]) if "ex_short" in c_info else None,
            "ex_core": list(c_info["ex_core"]) if "ex_core" in c_info else None,
            "ex_ext": list(c_info["ex_ext"]) if "ex_ext" in c_info else None,
            "ri_intron": list(c_info["ri_intron"]) if "ri_intron" in c_info else None,
            "event_index": 0
        }
        sashimi_dict[top_gene_symbol] = entry
        sashimi_dict[top_gene_symbol.upper()] = entry
        sashimi_events_map[top_gene_symbol.upper()] = [entry]

    # No synthetic replicate fallbacks: if an event lacks replicate data, it is faithfully omitted from replicateProfilesMap

    sashimi_data_json = _safe_json_for_script(sashimi_dict)
    sashimi_events_json = _safe_json_for_script(sashimi_events_map)
    replicate_profiles_json = _safe_json_for_script(replicate_profiles_map)

    # 7. Splicing Target Genes for GO / KEGG Enrichment (strictly significant or slider-candidate genes; never background)
    splicing_genes = list(initial_sig_symbols) if initial_sig_symbols else list(candidate_symbols)
    enrichment_input_genes_upper = sorted(list({str(g).strip().upper() for g in splicing_genes if g and str(g).strip()}))

    # Pre-generate GO & KEGG Enrichment for Significant Splicing Targets
    kegg_lib = "KEGG_2019_Mouse" if ("mouse" in str(organism).lower() or "mus" in str(organism).lower()) else "KEGG_2021_Human"

    def _call_enrichment(genes, gsets):
        if not genes:
            return None
        try:
            sig_params = inspect.signature(fetch_enrichment).parameters
            has_var_kw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in sig_params.values())
            if has_var_kw or ("background" in sig_params and "candidate_universe" in sig_params):
                return fetch_enrichment(
                    genes,
                    gene_sets=gsets,
                    top_n=30,
                    background=enrichment_bg_size,
                    candidate_universe=candidate_symbols
                )
        except Exception:
            pass
        return fetch_enrichment(genes, gene_sets=gsets, top_n=30)

    df_go = _call_enrichment(splicing_genes, ["GO_Biological_Process_2023"])
    df_kegg = _call_enrichment(splicing_genes, [kegg_lib])

    def _parse_pathway_size(overlap_str: str) -> int:
        if overlap_str and "/" in str(overlap_str):
            try:
                return int(str(overlap_str).split("/")[1].strip())
            except (ValueError, IndexError):
                return 0
        return 0

    go_records = []
    if df_go is not None and not df_go.empty:
        for _, r in df_go.iterrows():
            pval = float(r.get('P-value', 1.0))
            adj_pval = float(r.get('Adjusted P-value', pval))
            log_p = round(-math.log10(max(pval, 1e-50)), 2) if pval > 0 else 50.0
            ov_str = str(r.get('Overlap', ''))
            genes_str = str(r.get('Genes', ''))
            cand_genes_str = str(r.get('Candidate_Genes') or genes_str)
            go_records.append({
                "term": str(r.get('Term', '')),
                "overlap": ov_str,
                "pathwaySize": _parse_pathway_size(ov_str),
                "rawPvalue": pval,
                "rawAdjPvalue": adj_pval,
                "pvalue": f"{pval:.2e}",
                "adjPvalue": f"{adj_pval:.2e}",
                "logP": log_p,
                "genes": genes_str,
                "candidateGenes": cand_genes_str
            })

    kegg_records = []
    if df_kegg is not None and not df_kegg.empty:
        for _, r in df_kegg.iterrows():
            pval = float(r.get('P-value', 1.0))
            adj_pval = float(r.get('Adjusted P-value', pval))
            log_p = round(-math.log10(max(pval, 1e-50)), 2) if pval > 0 else 50.0
            ov_str = str(r.get('Overlap', ''))
            genes_str = str(r.get('Genes', ''))
            cand_genes_str = str(r.get('Candidate_Genes') or genes_str)
            kegg_records.append({
                "term": str(r.get('Term', '')),
                "overlap": ov_str,
                "pathwaySize": _parse_pathway_size(ov_str),
                "rawPvalue": pval,
                "rawAdjPvalue": adj_pval,
                "pvalue": f"{pval:.2e}",
                "adjPvalue": f"{adj_pval:.2e}",
                "logP": log_p,
                "genes": genes_str,
                "candidateGenes": cand_genes_str
            })

    go_records_json = _safe_json_for_script(go_records)
    kegg_records_json = _safe_json_for_script(kegg_records)
    enrichment_input_genes_json = _safe_json_for_script(enrichment_input_genes_upper)
    organism_json = _safe_json_for_script(str(organism))

    # 9. Compact JSON dataset for client-side JS engine (lightweight ~1.5MB)
    def _calc_log_fdr(v):
        try:
            val = float(v)
            if not math.isfinite(val) or val >= 1.0:
                return 0.0
            if val <= 0:
                return 20.0
            return round(-math.log10(max(val, 1e-20)), 3)
        except Exception:
            return 0.0

    df_volcano_events = df_volcano_events.with_columns([
        pl.col("as_fdr").map_elements(_calc_log_fdr, return_dtype=pl.Float64).alias("log_fdr")
    ])

    essential_cols = [c for c in [
        "geneSymbol", "gene_id", "delta_psi", "as_fdr", "log_fdr", "as_pvalue",
        "event_type", "coordinates", "inc_counts", "exc_counts",
        "log2FoldChange", "deg_fdr"
    ] if c in df_volcano_events.columns]

    # Priority sorting: Significant splicing targets first -> sorted by as_fdr -> |delta_psi|
    df_sorted = df_volcano_events.with_columns([
        ((pl.col("delta_psi").abs() >= delta_psi_cutoff) & (pl.col("as_fdr") <= as_fdr_cutoff))
        .alias("is_sig_target"),
        pl.col("delta_psi").abs().alias("_abs_dpsi"),
    ]).sort(["is_sig_target", "as_fdr", "_abs_dpsi"], descending=[True, False, True])

    df_compact = df_sorted.select(essential_cols)

    # Round effect size floats (leave p-values/FDR unrounded to preserve small float exponents like 1e-15)
    round_exprs = []
    if "delta_psi" in df_compact.columns:
        round_exprs.append(pl.col("delta_psi").round(4))
    if "log2FoldChange" in df_compact.columns:
        round_exprs.append(pl.col("log2FoldChange").round(4))

    if round_exprs:
        df_compact = df_compact.with_columns(round_exprs)

    raw_data_json = df_compact.to_pandas().to_json(orient="records", double_precision=15).replace("</", "<\\/")

    # 10. Dynamically build gene -> pathways map from actual GO and KEGG enrichment results
    gene_pathway_map = {}
    for df_enr, key in [(df_go, "go"), (df_kegg, "kegg")]:
        if df_enr is not None and not df_enr.empty:
            df_enr_pd = df_enr.to_pandas() if isinstance(df_enr, pl.DataFrame) else df_enr
            for _, row in df_enr_pd.iterrows():
                term = str(row.get("Term", ""))
                genes_str = str(row.get("Genes", ""))
                for g in genes_str.split(";"):
                    g_clean = g.strip().upper()
                    if g_clean and g_clean != "N/A":
                        if g_clean not in gene_pathway_map:
                            gene_pathway_map[g_clean] = {"go": [], "kegg": []}
                        if term not in gene_pathway_map[g_clean][key]:
                            gene_pathway_map[g_clean][key].append(term)
    gene_pathway_json = _safe_json_for_script(gene_pathway_map)

    # 11. Annotate candidate splicing target events using real GTF CDS structure and FASTA
    isoform_source_df = target_candidates
    isoform_df = annotate_isoform_events(isoform_source_df, gtf_path=gtf_path, fasta_path=fasta_path)

    isoform_rows_list = []
    isoform_records_list = []
    top_sym_upper = top_gene_symbol.strip().upper() if top_gene_symbol else ""

    for _, r in isoform_df.iterrows():
        gene_sym = str(r['geneSymbol']).strip()
        gene_sym_upper = gene_sym.upper()

        if top_sym_upper and gene_sym_upper == top_sym_upper:
            nmd_badge_style = "background:#FEF2F2; color:#EF4444; border:1px solid #EF4444;" if "NMD Sensitive" in str(r['nmd_prediction']) else "background:#EFF6FF; color:#2563EB; border:1px solid #3B82F6;"
            tier_str = str(r.get('impairment_tier', ''))
            risk_badge_style = "background:#FEF2F2; color:#DC2626; border:1px solid #EF4444; font-weight:800;" if ("LoF" in tier_str or "Sensitive" in tier_str) else ("background:#FFFBEB; color:#D97706; border:1px solid #F59E0B; font-weight:800;" if ("Frame-Shift" in tier_str or "Truncated" in tier_str or "Aberrant" in tier_str) else "background:#EFF6FF; color:#2563EB; border:1px solid #3B82F6; font-weight:800;")
            isoform_rows_list.append(f"""
                <tr class="isoform-data-row" data-gene="{gene_sym_upper}">
                    <td><b>{gene_sym}</b></td>
                    <td><span class="badge" style="{risk_badge_style}">{r['impairment_tier']}</span></td>
                    <td><span style="font-size:12px; font-weight:600; color:#334155;">{r['primary_dysfunction_cause']}</span></td>
                    <td><span class="badge" style="background:#F1F5F9; color:#334155; font-weight:700;">{r['event_type']}</span></td>
                    <td><code>{r['transcript_id']}</code></td>
                    <td><span style="font-size:12px; color:#64748B;">{r['coordinates']}</span></td>
                    <td><b style="color:#2563EB;">{r['delta_psi']:.3f}</b></td>
                    <td><b style="color:{'#DC2626' if r['log2FoldChange'] > 0 else '#2563EB'};">{r['log2FoldChange']:.3f}</b></td>
                    <td>{r['cds_frame']}</td>
                    <td><span class="badge" style="{nmd_badge_style}">{r['nmd_prediction']}</span><br><span style="font-size:11px; color:#64748B;">{r['ptc_position']}</span></td>
                    <td><b>{r['protein_domain']}</b></td>
                    <td><span style="font-size:12px; color:#475569;">{r['localization_consequence']}</span></td>
                </tr>
            """)

        isoform_records_list.append({
            "gene_symbol": gene_sym,
            "impairment_tier": str(r.get("impairment_tier", "")),
            "primary_dysfunction_cause": str(r.get("primary_dysfunction_cause", "")),
            "event_type": str(r.get("event_type", "")),
            "transcript_id": str(r.get("transcript_id", "")),
            "coordinates": str(r.get("coordinates", "")),
            "delta_psi": float(r.get("delta_psi", 0.0)),
            "log2FoldChange": float(r.get("log2FoldChange", 0.0)),
            "cds_frame": str(r.get("cds_frame", "")),
            "nmd_prediction": str(r.get("nmd_prediction", "")),
            "ptc_position": str(r.get("ptc_position", "")),
            "protein_domain": str(r.get("protein_domain", "")),
            "localization_consequence": str(r.get("localization_consequence", ""))
        })

    if not isoform_rows_list:
        isoform_rows_list.append(f"""
            <tr><td colspan="12" style="text-align:center; color:#64748B; padding:20px; font-weight:600;">Active splicing target records loaded ({len(isoform_records_list)} events). Select a gene to view isoform details.</td></tr>
        """)

    isoform_table_rows_html = "\n".join(isoform_rows_list)
    isoform_records_json = _safe_json_for_script(isoform_records_list)

    # 12. Generate Self-Contained HTML Document
    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>GenSplice-Agent Interactive Light Mode Report</title>
    <style>
        :root {{
            --bg-body: #F8FAFC;
            --bg-card: #FFFFFF;
            --border-color: #E2E8F0;
            --text-main: #0F172A;
            --text-muted: #64748B;
            --blue-inc: #2563EB;
            --red-exc: #E11D48;
            --purple-target: #8B5CF6;
        }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
            background-color: var(--bg-body);
            color: var(--text-main);
            margin: 0;
            padding: 24px;
            line-height: 1.5;
        }}
        .header {{
            background: linear-gradient(135deg, #FFFFFF 0%, #F1F5F9 100%);
            border: 1px solid var(--border-color);
            color: var(--text-main);
            padding: 28px 32px;
            border-radius: 16px;
            margin-bottom: 24px;
            box-shadow: 0 4px 6px -1px rgba(0, 0, 0, 0.05);
        }}
        .header h1 {{ margin: 0 0 8px 0; font-size: 28px; font-weight: 800; color: #0F172A; }}
        .header p {{ margin: 0; color: var(--text-muted); font-size: 15px; }}

        .kpi-container {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
            gap: 16px;
            margin-top: 20px;
            margin-bottom: 12px;
        }}
        .kpi-card {{
            background: var(--bg-card);
            border-radius: 12px;
            padding: 18px;
            border: 1px solid var(--border-color);
            box-shadow: 0 1px 3px rgba(0, 0, 0, 0.05);
            text-align: center;
        }}
        .kpi-card .value {{ font-size: 32px; font-weight: 800; margin-top: 4px; }}
        .kpi-card .label {{ font-size: 12px; color: var(--text-muted); text-transform: uppercase; letter-spacing: 0.5px; font-weight: 700; }}
        
        .card {{
            background: var(--bg-card);
            border-radius: 16px;
            padding: 24px;
            margin-bottom: 24px;
            border: 1px solid var(--border-color);
            box-shadow: 0 4px 6px -1px rgba(0, 0, 0, 0.05);
            transition: all 0.3s ease;
        }}
        .card h2 {{ margin-top: 0; font-size: 20px; color: var(--text-main); border-bottom: 2px solid var(--border-color); padding-bottom: 12px; }}

        @keyframes card-glow {{
            0% {{ box-shadow: 0 0 0 rgba(139, 92, 246, 0); transform: scale(1); }}
            50% {{ box-shadow: 0 0 25px rgba(139, 92, 246, 0.45); transform: scale(1.008); }}
            100% {{ box-shadow: 0 4px 6px -1px rgba(0, 0, 0, 0.05); transform: scale(1); }}
        }}
        .card-updating {{
            animation: card-glow 0.65s cubic-bezier(0.4, 0, 0.2, 1);
        }}

        .chart-layout-grid {{
            display: grid;
            grid-template-columns: 1fr 340px;
            gap: 24px;
            align-items: start;
        }}

        .right-control-panel {{
            background: #F8FAFC;
            border-radius: 14px;
            padding: 20px;
            border: 2px solid #3B82F6;
            box-shadow: 0 4px 12px rgba(59, 130, 246, 0.1);
            display: flex;
            flex-direction: column;
            gap: 20px;
        }}
        .right-control-panel h3 {{
            margin: 0;
            font-size: 16px;
            color: var(--text-main);
            border-bottom: 1px solid var(--border-color);
            padding-bottom: 8px;
        }}

        .slider-group {{
            display: flex;
            flex-direction: column;
            gap: 6px;
        }}
        .slider-group label {{
            font-weight: 700;
            font-size: 13px;
            display: flex;
            justify-content: space-between;
        }}
        .slider-group input[type=range] {{
            width: 100%;
            height: 6px;
            cursor: pointer;
            border-radius: 3px;
        }}

        .slider-as input[type=range] {{ accent-color: var(--blue-inc); }}
        .slider-fdr input[type=range] {{ accent-color: #4F46E5; }}

        .btn-download-csv {{
            background-color: #3B82F6;
            color: #FFFFFF;
            border: none;
            border-radius: 8px;
            padding: 12px 16px;
            font-size: 14px;
            font-weight: 700;
            cursor: pointer;
            display: flex;
            align-items: center;
            justify-content: center;
            gap: 8px;
            box-shadow: 0 2px 6px rgba(59, 130, 246, 0.3);
            transition: all 0.2s ease;
        }}
        .btn-download-csv:hover {{
            background-color: #2563EB;
            transform: translateY(-1px);
        }}

        .btn-generate-enrichment {{
            background: linear-gradient(135deg, #8B5CF6 0%, #6D28D9 100%);
            color: #FFFFFF;
            border: none;
            border-radius: 10px;
            padding: 14px 20px;
            font-size: 15px;
            font-weight: 800;
            cursor: pointer;
            display: flex;
            align-items: center;
            justify-content: center;
            gap: 10px;
            box-shadow: 0 4px 14px rgba(139, 92, 246, 0.4);
            transition: all 0.25s cubic-bezier(0.4, 0, 0.2, 1);
            width: 100%;
            margin-top: 10px;
            position: relative;
        }}
        .btn-generate-enrichment:hover {{
            background: linear-gradient(135deg, #7C3AED 0%, #5B21B6 100%);
            transform: translateY(-2px) scale(1.02);
            box-shadow: 0 6px 20px rgba(139, 92, 246, 0.6);
        }}
        .btn-generate-enrichment:active {{
            transform: translateY(1px) scale(0.97);
        }}

        .legend-title-desc {{
            font-size: 14px;
            font-weight: 800;
            color: #0F172A;
            margin-bottom: 6px;
        }}

        .legend-guide {{
            background: #FFFFFF;
            border-radius: 8px;
            padding: 12px;
            border: 1px solid var(--border-color);
            font-size: 13px;
            display: flex;
            flex-direction: column;
            gap: 8px;
        }}
        .legend-item {{
            display: flex;
            align-items: center;
            gap: 8px;
            font-weight: 600;
        }}
        .legend-dot {{
            width: 12px;
            height: 12px;
            border-radius: 50%;
            display: inline-block;
        }}

        .data-table {{ width: 100%; border-collapse: collapse; margin-top: 0; font-size: 14px; color: var(--text-main); }}
        .data-table th, .data-table td {{ padding: 12px 16px; text-align: left; border-bottom: 1px solid var(--border-color); }}
        .data-table th {{ background-color: #F1F5F9; font-weight: 600; color: #475569; position: sticky; top: 0; z-index: 2; box-shadow: 0 1px 2px rgba(0,0,0,0.05); }}
        .badge {{ display: inline-block; padding: 3px 8px; border-radius: 6px; font-size: 12px; font-weight: 600; }}
        .badge-blue {{ background-color: rgba(59, 130, 246, 0.15); color: #3B82F6; border: 1px solid #3B82F6; }}
        .footer {{ text-align: center; color: var(--text-muted); font-size: 13px; margin-top: 40px; padding-top: 20px; border-top: 1px solid var(--border-color); }}
    </style>
</head>
<body>
    <div class="header">
        <h1>🧬 GenSplice-Agent Interactive Light Report</h1>
        <p>Alternative Splicing Volcano Plot & Downstream Functional Validation Engine</p>
        <div style="margin-top: 12px; display: flex; flex-wrap: wrap; gap: 8px; font-size: 12px; color: #334155;">
            <span class="badge" style="background:#EFF6FF; color:#1D4ED8; border:1px solid #BFDBFE;"><b>DEG Engine:</b> {deg_engine_label}</span>
            <span class="badge" style="background:#F0FDF4; color:#15803D; border:1px solid #BBF7D0;"><b>Splicing Engine:</b> {rmats_mode_label}</span>
            <span class="badge" style="background:#F8FAFC; color:#475569; border:1px solid #CBD5E1;"><b>ORA Universe:</b> {bg_source_desc}</span>
            <span class="badge" style="background:#F8FAFC; color:#475569; border:1px solid #CBD5E1;"><b>Organism:</b> {organism}</span>
        </div>
    </div>

    <!-- Alternative Splicing Volcano Plot Section -->
    <div class="card">
        <h2>🌋 Alternative Splicing Volcano Plot & Target Selector</h2>
        <div class="chart-layout-grid">
            <!-- Left: Plot Canvas -->
            <div id="plot-wrapper">
                {volcano_html}
            </div>

            <!-- Right: Interactive Controls & CSV Download Panel -->
            <div class="right-control-panel">
                <h3>🎛️ Splicing Threshold Controls</h3>
                
                <div class="slider-group slider-as">
                    <label for="psi-slider">
                        <span style="color: var(--blue-inc);">|ΔPSI| Cutoff (Effect Size):</span>
                        <span id="psi-val">{delta_psi_cutoff:.2f}</span>
                    </label>
                    <input type="range" id="psi-slider" min="0.01" max="{max(0.50, delta_psi_cutoff):.2f}" step="0.01" value="{delta_psi_cutoff}">
                </div>

                <div class="slider-group slider-fdr">
                    <label for="fdr-slider">
                        <span style="color: #4F46E5;">rMATS FDR Cutoff (Significance):</span>
                        <span id="fdr-val">{as_fdr_cutoff:.3f}</span>
                    </label>
                    <input type="range" id="fdr-slider" min="0.001" max="{max(0.20, as_fdr_cutoff):.3f}" step="0.001" value="{as_fdr_cutoff}">
                </div>

                <button class="btn-download-csv" id="download-csv-btn">
                    📥 Download Filtered Splicing Targets (.csv)
                </button>

                <!-- Color Classification Section (Outside Plot) -->
                <div>
                    <div class="legend-title-desc">Splicing Classification:</div>
                    <div class="legend-guide">
                        <div class="legend-item">
                            <span class="legend-dot" style="background: var(--blue-inc);"></span>
                            <span><b>Inclusion Favored:</b> ΔPSI ≥ +θ & FDR ≤ α</span>
                        </div>
                        <div class="legend-item">
                            <span class="legend-dot" style="background: var(--red-exc);"></span>
                            <span><b>Exclusion Favored:</b> ΔPSI ≤ -θ & FDR ≤ α</span>
                        </div>
                        <div class="legend-item">
                            <span class="legend-dot" style="background: #94A3B8;"></span>
                            <span><b>Non-Significant:</b> Invariant Background</span>
                        </div>
                    </div>
                </div>

                <!-- Generate GO / KEGG Button directly below Color Classification -->
                <button class="btn-generate-enrichment" id="generate-enrichment-btn">
                    🚀 Generate GO / KEGG
                </button>
            </div>
        </div>

        <!-- KPI Cards Positioned DIRECTLY BELOW Volcano Plot -->
        <div class="kpi-container">
            <div class="kpi-card">
                <div class="label">Total Splicing Events</div>
                <div class="value" id="kpi-total">{kpis['total']}</div>
            </div>
            <div class="kpi-card" style="border-top: 4px solid var(--purple-target);">
                <div class="label" style="color: var(--purple-target);">Significant Targets</div>
                <div class="value" style="color: var(--purple-target);" id="kpi-sig">{kpis['significant']}</div>
            </div>
            <div class="kpi-card" style="border-top: 4px solid var(--blue-inc);">
                <div class="label" style="color: var(--blue-inc);">Inclusion Favored</div>
                <div class="value" style="color: var(--blue-inc);" id="kpi-inc">{kpis['inclusion']}</div>
            </div>
            <div class="kpi-card" style="border-top: 4px solid var(--red-exc);">
                <div class="label" style="color: var(--red-exc);">Exclusion Favored</div>
                <div class="value" style="color: var(--red-exc);" id="kpi-exc">{kpis['exclusion']}</div>
            </div>
            <div class="kpi-card" style="border-top: 4px solid #94A3B8;">
                <div class="label" style="color: #64748B;">Non-Significant</div>
                <div class="value" style="color: #64748B;" id="kpi-nonsig">{kpis['non_significant']}</div>
            </div>
        </div>
    </div>

    <!-- GO Term Enrichment Section -->
    <div class="card" id="go-card-section">
        <div style="display: flex; justify-content: space-between; align-items: center; border-bottom: 2px solid var(--border-color); padding-bottom: 12px; margin-bottom: 12px;">
            <h2 id="go-title" style="margin: 0; border: none; padding: 0;">🧬 GO Term Biological Process Enrichment (Significant Splicing Targets)</h2>
            <button class="btn-download-csv" id="download-go-csv-btn">
                📥 Download GO Table (.csv)
            </button>
        </div>
        <div id="go-notice" style="font-size: 13px; color: #2563EB; font-weight: 600; margin-top: 8px;"></div>
        <div id="go-chart-container" style="margin-top: 16px;">
            <div id="go-placeholder" style="padding: 40px 20px; text-align: center; color: #64748B; background: #F8FAFC; border: 1px dashed #CBD5E1; border-radius: 8px;">
                <p style="margin: 0; font-size: 15px; font-weight: 600;">📊 GO Biological Process Enrichment Ready</p>
                <p style="margin: 6px 0 0; font-size: 13px; color: #94A3B8;">Click the <b>'🚀 Generate GO / KEGG'</b> button in the Threshold Controls panel above to compute and visualize enriched terms for active splicing targets.</p>
            </div>
            <div id="plotly-go-div" style="width: 100%; height: 380px; display: none;"></div>
        </div>
    </div>

    <!-- KEGG Pathway Enrichment Section -->
    <div class="card" id="kegg-card-section">
        <div style="display: flex; justify-content: space-between; align-items: center; border-bottom: 2px solid var(--border-color); padding-bottom: 12px; margin-bottom: 12px;">
            <h2 id="kegg-title" style="margin: 0; border: none; padding: 0;">🛤️ KEGG Pathway Enrichment (Significant Splicing Targets)</h2>
            <button class="btn-download-csv" id="download-kegg-csv-btn">
                📥 Download KEGG Table (.csv)
            </button>
        </div>
        <div id="kegg-notice" style="font-size: 13px; color: #7C3AED; font-weight: 600; margin-top: 8px;"></div>
        <div id="kegg-chart-container" style="margin-top: 16px;">
            <div id="kegg-placeholder" style="padding: 40px 20px; text-align: center; color: #64748B; background: #F8FAFC; border: 1px dashed #CBD5E1; border-radius: 8px;">
                <p style="margin: 0; font-size: 15px; font-weight: 600;">🛤️ KEGG Pathway Enrichment Ready</p>
                <p style="margin: 6px 0 0; font-size: 13px; color: #94A3B8;">Click the <b>'🚀 Generate GO / KEGG'</b> button in the Threshold Controls panel above to compute and visualize enriched pathways for active splicing targets.</p>
            </div>
            <div id="plotly-kegg-div" style="width: 100%; height: 380px; display: none;"></div>
        </div>
    </div>

    <!-- SECTION 1: NCBI / PubMed Automated Gene & Literature Explorer Card -->
    <div class="card" id="ncbi-pubmed-card">
        <h2 style="color: #0F172A; border-bottom: 2px solid #E2E8F0; padding-bottom: 10px; margin-top: 0;">📚 NCBI / PubMed Automated Gene & Literature Explorer</h2>
        
        <div style="margin-top: 16px; margin-bottom: 16px;">
            <label for="ncbi-gene-select" style="font-weight: 700; font-size: 14px; margin-right: 10px;">🔍 Select Splicing Target Gene:</label>
            <select id="ncbi-gene-select" style="padding: 8px 14px; border-radius: 8px; border: 1px solid #CBD5E1; font-weight: 700; font-size: 14px; background: #FFFFFF; cursor: pointer;">
            </select>
        </div>

        <div style="display: grid; grid-template-columns: 1fr 1fr; gap: 20px;" id="ncbi-detail-grid">
            <div style="background-color: #FFFFFF; border: 1px solid #CBD5E1; border-radius: 12px; padding: 20px;">
                <h4 style="margin-top: 0; color: #0F172A; border-bottom: 2px solid #E2E8F0; padding-bottom: 8px;" id="ncbi-gene-title">🧬 NCBI Gene Details</h4>
                <p id="ncbi-official-name"><b>Official Name:</b> Loading...</p>
                <p id="ncbi-meta"><b>NCBI Gene ID:</b> <code>-</code> | <b>Map Location:</b> -</p>
                <p id="ncbi-summary-desc" style="font-size: 0.92rem; color: #475569; line-height: 1.55; margin-top: 10px;">Select a gene to inspect description.</p>
            </div>
            <div>
                <h4 style="margin-top: 0; color: #0F172A;" id="pubmed-list-title">📖 Recent PubMed Literature</h4>
                <div id="pubmed-papers-container" style="display: flex; flex-direction: column; gap: 10px;">
                </div>
            </div>
        </div>
    </div>

    <!-- SECTION 2: Event-Level Isoform Annotation & NMD Prediction Card -->
    <div class="card" id="isoform-annotation-card">
        <div style="display: flex; justify-content: space-between; align-items: center; border-bottom: 2px solid #E2E8F0; padding-bottom: 10px; margin-bottom: 12px;">
            <h2 style="color: #0F172A; margin: 0; border: none; padding: 0;">🧬 Event-Level Isoform Annotation & NMD Prediction Matrix</h2>
            <button class="btn-download-csv" id="download-isoform-csv-btn">
                📥 Download Filtered Isoforms (.csv)
            </button>
        </div>

        <div style="display: flex; justify-content: space-between; align-items: center; margin-top: 10px; margin-bottom: 12px; background: #F8FAFC; padding: 10px 16px; border-radius: 8px; border: 1px solid #E2E8F0;">
            <span style="font-size: 13px; color: #334155; font-weight: 600;">
                🔗 Synchronized Target: <b id="isoform-filter-gene" style="color: #1E40AF; font-size: 14px;">-</b> <span id="isoform-filter-count" style="font-size: 12px; color: #64748B; margin-left: 6px;"></span>
            </span>
            <button id="isoform-toggle-view-btn" style="background: #FFFFFF; border: 1px solid #CBD5E1; border-radius: 6px; padding: 5px 12px; font-size: 12px; color: #334155; cursor: pointer; font-weight: 700; box-shadow: 0 1px 2px rgba(0,0,0,0.05);">
                👁️ Show All Active Genes
            </button>
        </div>

        <div style="overflow-x: auto; overflow-y: auto; max-height: 420px; border: 1px solid #CBD5E1; border-radius: 8px;">
            <table class="data-table" id="isoform-table">
                <thead>
                    <tr>
                        <th>Gene</th>
                        <th>Coding Impact & LoF Classification</th>
                        <th>Molecular Consequence</th>
                        <th>Event Type</th>
                        <th>Transcript ID</th>
                        <th>Coordinates</th>
                        <th>ΔPSI</th>
                        <th>Log₂FC</th>
                        <th>CDS Reading Frame</th>
                        <th>PTC & NMD Status</th>
                        <th>Exon Segment</th>
                        <th>Cellular Consequence</th>
                    </tr>
                </thead>
                <tbody id="isoform-table-body">
                    {isoform_table_rows_html}
                </tbody>
            </table>
        </div>
    </div>

    <!-- SECTION 3: Visual Exon-Intron Sashimi Structure Engine Card -->
    <div class="card" id="sashimi-card">
        <div style="display: flex; justify-content: space-between; align-items: center; border-bottom: 2px solid #E2E8F0; padding-bottom: 10px; margin-bottom: 12px; flex-wrap: wrap; gap: 10px;">
            <h2 style="color: #0F172A; margin: 0; border: none; padding: 0;">🧩 Visual Exon-Intron Structure & Sashimi Engine</h2>
            <div style="display: flex; align-items: center; gap: 12px; flex-wrap: wrap;">
                <div style="display: flex; align-items: center; gap: 6px;">
                    <label for="sashimi-gene-select" style="font-size: 13px; font-weight: 700; color: #334155;">Target Gene:</label>
                    <select id="sashimi-gene-select" style="padding: 6px 12px; border-radius: 6px; border: 1px solid #CBD5E1; font-size: 13px; font-weight: 700; background: #FFFFFF; cursor: pointer;"></select>
                </div>
                <div style="display: flex; align-items: center; gap: 6px;">
                    <label for="sashimi-event-select" id="sashimi-event-select-label" style="font-size: 13px; font-weight: 700; color: #334155;">Splicing Event:</label>
                    <select id="sashimi-event-select" style="padding: 6px 12px; border-radius: 6px; border: 1px solid #CBD5E1; font-size: 13px; font-weight: 600; background: #FFFFFF; cursor: pointer;"></select>
                </div>
            </div>
        </div>
        <div id="sashimi-chart-container" style="margin-top: 8px; width: 100%;">
            {sashimi_html}
        </div>
        <div style="text-align: center; margin-top: 12px; padding-top: 10px; border-top: 1px solid #E2E8F0; font-size: 15px; font-weight: 700; color: #1E293B;">
            📊 <span id="sashimi-title-text">{sashimi_title_text}</span>
        </div>
    </div>

    <!-- SECTION 4: Sample-Level Replicate PSI & Junction Depth Profile Card -->
    <div class="card" id="replicate-profile-card">
        <div style="display: flex; justify-content: space-between; align-items: center; border-bottom: 2px solid #E2E8F0; padding-bottom: 10px; margin-bottom: 14px; flex-wrap: wrap; gap: 10px;">
            <div>
                <h2 style="color: #0F172A; margin: 0; border: none; padding: 0;">🔬 Sample-Level Replicate PSI & Junction Depth Profile</h2>
                <div style="font-size: 13px; color: #64748B; font-weight: 600; margin-top: 3px;">
                    Biological Replicate Concordance & Raw Inclusion / Skipping Read Count Decomposition
                </div>
            </div>
            <div style="display: flex; align-items: center; gap: 12px; flex-wrap: wrap;">
                <div style="display: flex; align-items: center; gap: 6px;">
                    <label for="replicate-event-select" id="replicate-event-select-label" style="font-size: 13px; font-weight: 700; color: #334155;">Splicing Event:</label>
                    <select id="replicate-event-select" style="padding: 6px 12px; border-radius: 6px; border: 1px solid #CBD5E1; font-size: 13px; font-weight: 600; background: #FFFFFF; cursor: pointer;"></select>
                </div>
            </div>
        </div>

        <!-- KPI summary banner for selected gene event -->
        <div style="display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 12px; margin-bottom: 16px;">
            <div style="background: #F8FAFC; border: 1px solid #E2E8F0; border-radius: 8px; padding: 12px 14px;">
                <div style="font-size: 11px; font-weight: 700; color: #64748B; text-transform: uppercase;">Control Mean PSI</div>
                <div id="rep-kpi-ctrl-psi" style="font-size: 20px; font-weight: 800; color: #2563EB; margin-top: 4px;">-</div>
            </div>
            <div style="background: #F8FAFC; border: 1px solid #E2E8F0; border-radius: 8px; padding: 12px 14px;">
                <div style="font-size: 11px; font-weight: 700; color: #64748B; text-transform: uppercase;">Treatment Mean PSI</div>
                <div id="rep-kpi-treat-psi" style="font-size: 20px; font-weight: 800; color: #E11D48; margin-top: 4px;">-</div>
            </div>
            <div style="background: #F8FAFC; border: 1px solid #E2E8F0; border-radius: 8px; padding: 12px 14px;">
                <div style="font-size: 11px; font-weight: 700; color: #64748B; text-transform: uppercase;">ΔPSI (Inclusion Shift)</div>
                <div id="rep-kpi-delta-psi" style="font-size: 20px; font-weight: 800; color: #0F172A; margin-top: 4px;">-</div>
            </div>
            <div style="background: #F8FAFC; border: 1px solid #E2E8F0; border-radius: 8px; padding: 12px 14px;">
                <div style="font-size: 11px; font-weight: 700; color: #64748B; text-transform: uppercase;">Replicate Concordance</div>
                <div id="rep-kpi-concordance" style="font-size: 16px; font-weight: 800; color: #16A34A; margin-top: 4px;">-</div>
            </div>
            <div style="background: #F8FAFC; border: 1px solid #E2E8F0; border-radius: 8px; padding: 12px 14px;">
                <div style="font-size: 11px; font-weight: 700; color: #64748B; text-transform: uppercase;">Statistical Significance</div>
                <div id="rep-kpi-fdr-text" style="font-size: 13px; font-weight: 700; color: #475569; margin-top: 6px;">-</div>
            </div>
        </div>

        <!-- 2 Column Chart Grid: Left = Replicate PSI Bar, Right = IJC vs SJC Junction Counts Stacked Bar -->
        <div style="display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 16px; margin-bottom: 16px;">
            <div style="border: 1px solid #E2E8F0; border-radius: 8px; padding: 12px; background: #FFFFFF;">
                <div style="font-size: 14px; font-weight: 700; color: #1E293B; margin-bottom: 6px;">📊 Replicate-Level PSI (Percent Spliced In)</div>
                <div id="plotly-replicate-psi-div" style="height: 300px; width: 100%;"></div>
            </div>
            <div style="border: 1px solid #E2E8F0; border-radius: 8px; padding: 12px; background: #FFFFFF;">
                <div style="font-size: 14px; font-weight: 700; color: #1E293B; margin-bottom: 6px;">📈 Junction Read Depth (IJC vs. SJC)</div>
                <div id="plotly-replicate-reads-div" style="height: 300px; width: 100%;"></div>
            </div>
        </div>

        <!-- Replicate Sample Breakdown Table -->
        <div style="overflow-x: auto; border: 1px solid #CBD5E1; border-radius: 8px;">
            <table class="data-table">
                <thead>
                    <tr>
                        <th>Sample ID</th>
                        <th>Experimental Group</th>
                        <th>Replicate PSI (Ψ)</th>
                        <th>Inclusion Junction Counts (IJC)</th>
                        <th>Skipping Junction Counts (SJC)</th>
                        <th>Total Junction Reads</th>
                        <th>Deviation from Group Mean</th>
                    </tr>
                </thead>
                <tbody id="replicate-table-body">
                    <!-- Populated dynamically -->
                </tbody>
            </table>
        </div>
    </div>

    <div class="footer">
        Generated automatically by GenSplice-Agent Pipeline • Light Mode Theme • DEG: {deg_engine_label} • {rmats_mode_label}{(' • ' + tool_ver_summary) if tool_ver_summary else ''}
    </div>

    <!-- Real-Time Threshold, Point Color Recalculation & Dynamic CSV Script -->
    <script>
        const totalSplicingCount = {kpis['total']};
        const enrichmentBgSize = {enrichment_bg_size};
        const rawGeneData = {raw_data_json};
        const genePathways = {gene_pathway_json};
        const sashimiGeneData = {sashimi_data_json};
        const sashimiEventsMap = {sashimi_events_json};
        const replicateProfilesMap = {replicate_profiles_json};
        const isoformRecords = {isoform_records_json};
        const baseGoRecords = {go_records_json};
        const baseKeggRecords = {kegg_records_json};
        const enrichmentInputGenes = {enrichment_input_genes_json};
        const currentOrganism = {organism_json};
        const liveGeneDataCache = new Map();
        let activeGeneQuery = "";
        let currentGoData = [];
        let currentKeggData = [];
        let isEnrichmentGenerated = false;
        
        const psiSlider = document.getElementById('psi-slider');
        const fdrSlider = document.getElementById('fdr-slider');
        const psiValLabel = document.getElementById('psi-val');
        const fdrValLabel = document.getElementById('fdr-val');
        const downloadBtn = document.getElementById('download-csv-btn');
        const generateBtn = document.getElementById('generate-enrichment-btn');
        const downloadGoBtn = document.getElementById('download-go-csv-btn');
        const downloadKeggBtn = document.getElementById('download-kegg-csv-btn');
        const downloadIsoformBtn = document.getElementById('download-isoform-csv-btn');
        const toggleIsoformBtn = document.getElementById('isoform-toggle-view-btn');
        const ncbiSelect = document.getElementById('ncbi-gene-select');
        const sashimiGeneSelect = document.getElementById('sashimi-gene-select');
        const sashimiEventSelect = document.getElementById('sashimi-event-select');
        const sashimiEventSelectLabel = document.getElementById('sashimi-event-select-label');
        const replicateEventSelect = document.getElementById('replicate-event-select');

        let currentFilteredGenes = [];

        // NCBI E-utilities Rate Limiter & Resilience Layer (NCBI max 3 req/sec per IP)
        let lastNcbiRequestTime = 0;
        const MIN_NCBI_INTERVAL_MS = 380; // Strictly throttled to ~2.6 req/sec to prevent HTTP 429
        const NCBI_TOOL_PARAMS = "tool=GenSpliceAgent&email={ncbi_email_encoded}";

        async function safeNcbiFetch(url, maxRetries = 2) {{
            const separator = url.includes("?") ? "&" : "?";
            const fullUrl = url.includes("tool=") ? url : `${{url}}${{separator}}${{NCBI_TOOL_PARAMS}}`;

            for (let attempt = 0; attempt <= maxRetries; attempt++) {{
                const now = Date.now();
                const waitMs = Math.max(0, MIN_NCBI_INTERVAL_MS - (now - lastNcbiRequestTime));
                if (waitMs > 0) {{
                    await new Promise(res => setTimeout(res, waitMs));
                }}
                lastNcbiRequestTime = Date.now();

                try {{
                    const resp = await fetch(fullUrl);
                    if (resp.status === 429) {{
                        console.warn(`NCBI Rate limit (429) on attempt ${{attempt + 1}}. Backing off...`);
                        if (attempt < maxRetries) {{
                            await new Promise(res => setTimeout(res, 800 * (attempt + 1)));
                            continue;
                        }}
                        return {{ ok: false, status: 429, data: null }};
                    }}
                    if (!resp.ok) {{
                        console.warn(`NCBI fetch HTTP ${{resp.status}} on attempt ${{attempt + 1}}`);
                        if (attempt < maxRetries) {{
                            await new Promise(res => setTimeout(res, 500 * (attempt + 1)));
                            continue;
                        }}
                        return {{ ok: false, status: resp.status, data: null }};
                    }}
                    const data = await resp.json();
                    return {{ ok: true, status: resp.status, data: data }};
                }} catch (err) {{
                    console.warn(`NCBI fetch network/parse error on attempt ${{attempt + 1}}:`, err);
                    if (attempt < maxRetries) {{
                        await new Promise(res => setTimeout(res, 600 * (attempt + 1)));
                        continue;
                    }}
                    return {{ ok: false, status: 0, error: err }};
                }}
            }}
            return {{ ok: false, status: 0, data: null }};
        }}

        async function fetchNcbiGene(upper) {{
            try {{
                const orgTerm = encodeURIComponent(currentOrganism || "Homo sapiens");
                let sUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term=${{encodeURIComponent(upper)}}[Gene+Name]+AND+${{orgTerm}}[Organism]&retmode=json`;
                let sRes = await safeNcbiFetch(sUrl);
                let idList = (sRes.ok && sRes.data?.esearchresult?.idlist) ? sRes.data.esearchresult.idlist : [];

                if (!idList.length) {{
                    sUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term=${{encodeURIComponent(upper)}}[Gene+Name]&retmode=json`;
                    sRes = await safeNcbiFetch(sUrl);
                    idList = (sRes.ok && sRes.data?.esearchresult?.idlist) ? sRes.data.esearchresult.idlist : [];
                }}

                if (idList.length > 0) {{
                    const geneId = idList[0];
                    const sumUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id=${{geneId}}&retmode=json`;
                    const sumRes = await safeNcbiFetch(sumUrl);
                    if (sumRes.ok && sumRes.data?.result?.[geneId]) {{
                        const ginfo = sumRes.data.result[geneId];
                        return {{
                            ncbi_id: geneId,
                            official_name: ginfo.description || `${{upper}} (${{currentOrganism || 'Homo sapiens'}})`,
                            chromosome: ginfo.maplocation || "N/A",
                            summary: ginfo.summary || `Official NCBI Gene record for ${{upper}}.`
                        }};
                    }}
                }}
            }} catch (err) {{
                console.warn("NCBI Gene live fetch warning:", err);
            }}
            return {{
                ncbi_id: "N/A",
                official_name: `${{upper}} (${{currentOrganism || 'Homo sapiens'}})`,
                chromosome: "N/A",
                summary: `Official NCBI Gene record for ${{upper}}. Click link above to view details directly on NCBI.`
            }};
        }}

        async function fetchPubMedLiterature(upper) {{
            try {{
                const pSearchUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=${{encodeURIComponent(upper)}}&retmax=3&sort=pub_date&retmode=json`;
                const pRes = await safeNcbiFetch(pSearchUrl);
                if (!pRes.ok) {{
                    return {{ papers: [], totalCount: 0, error: true, rateLimited: pRes.status === 429 }};
                }}
                const pData = pRes.data || {{}};
                const pmidList = pData.esearchresult?.idlist || [];
                const totalCount = parseInt(pData.esearchresult?.count || "0", 10);

                if (pmidList.length > 0) {{
                    const pSumUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=${{pmidList.join(",")}}&retmode=json`;
                    const pSumRes = await safeNcbiFetch(pSumUrl);
                    if (!pSumRes.ok) {{
                        return {{ papers: [], totalCount: totalCount, error: true, rateLimited: pSumRes.status === 429 }};
                    }}
                    const pSumData = pSumRes.data || {{}};
                    const pMap = pSumData.result || {{}};
                    const papers = [];

                    pmidList.forEach(pmid => {{
                        const p = pMap[pmid] || {{}};
                        const authorsList = p.authors || [];
                        let authorStr = "Unknown";
                        if (authorsList.length === 1) {{
                            authorStr = authorsList[0].name || "Unknown";
                        }} else if (authorsList.length > 1) {{
                            authorStr = `${{authorsList[0].name || "Unknown"}} et al.`;
                        }}

                        const pubDate = (p.pubdate || p.sortpubdate || "").split(" ")[0] || "Recent";
                        const journal = p.source || "Journal";
                        const title = p.title || `Research on ${{upper}} gene function`;

                        papers.push({{
                            pmid: pmid,
                            title: title,
                            authors: authorStr,
                            journal: journal,
                            pub_date: pubDate,
                            url: `https://pubmed.ncbi.nlm.nih.gov/${{pmid}}/`
                        }});
                    }});

                    return {{ papers: papers, totalCount: totalCount, error: false }};
                }}
                return {{ papers: [], totalCount: totalCount, error: false }};
            }} catch (err) {{
                console.warn("PubMed live fetch warning:", err);
                return {{ papers: [], totalCount: 0, error: true }};
            }}
        }}

        function displayNcbiData(symbol, data) {{
            const ncbi = (data && data.ncbi) ? data.ncbi : {{}};
            const geneId = (ncbi.ncbi_id && ncbi.ncbi_id !== 'N/A') ? ncbi.ncbi_id : null;
            const ncbiLink = geneId ? `https://www.ncbi.nlm.nih.gov/gene/${{geneId}}` : `https://www.ncbi.nlm.nih.gov/gene/?term=${{encodeURIComponent(symbol)}}`;
            const pubmedSearchUrl = `https://pubmed.ncbi.nlm.nih.gov/?term=${{encodeURIComponent(symbol)}}`;

            const geneTitle = document.getElementById('ncbi-gene-title');
            if (geneTitle) {{
                geneTitle.innerHTML = `🧬 NCBI Gene Details: <code style="color:#2563EB;">${{symbol}}</code> <a href="${{ncbiLink}}" target="_blank" rel="noopener noreferrer" style="font-size:12px; margin-left:8px; color:#2563EB; text-decoration:none; font-weight:700;">🔗 Open in NCBI ↗</a>`;
            }}
            const officialName = document.getElementById('ncbi-official-name');
            if (officialName) {{
                officialName.innerHTML = `<b>Official Name:</b> ${{ncbi.official_name || (symbol + ' (' + (currentOrganism || 'Homo sapiens') + ')')}}`;
            }}
            const meta = document.getElementById('ncbi-meta');
            if (meta) {{
                const idDisplay = geneId ? `<a href="${{ncbiLink}}" target="_blank" rel="noopener noreferrer" style="color:#2563EB; font-weight:700;">${{geneId}}</a>` : `<a href="${{ncbiLink}}" target="_blank" rel="noopener noreferrer" style="color:#2563EB; font-weight:700;">Search NCBI</a>`;
                meta.innerHTML = `<b>NCBI Gene ID:</b> ${{idDisplay}} | <b>Map Location:</b> ${{ncbi.chromosome || 'N/A'}}`;
            }}
            const summaryDesc = document.getElementById('ncbi-summary-desc');
            if (summaryDesc) {{
                summaryDesc.textContent = ncbi.summary || `Official NCBI summary for ${{symbol}}.`;
            }}

            const pubmedInfo = (data && data.pubmed) ? data.pubmed : {{ papers: [], totalCount: 0, error: false }};
            const pubmedList = pubmedInfo.papers || [];
            const pubContainer = document.getElementById('pubmed-papers-container');
            const pubTitle = document.getElementById('pubmed-list-title');

            if (pubTitle) {{
                pubTitle.innerHTML = `📖 Recent PubMed Literature <span style="font-size:12px; font-weight:600; color:#2563EB;">(Live NIH API)</span>`;
            }}

            if (pubContainer) {{
                if (pubmedList.length > 0) {{
                    let pubHtml = '';
                    pubmedList.forEach(paper => {{
                        pubHtml += `
                        <div style="background-color: #F8FAFC; border-left: 4px solid #3B82F6; border-radius: 8px; padding: 12px 14px; border: 1px solid #E2E8F0; margin-bottom: 8px;">
                            <a href="${{paper.url}}" target="_blank" rel="noopener noreferrer" style="text-decoration: none; font-weight: 700; color: #1D4ED8; font-size: 0.95rem; line-height: 1.45; display: block;">🔗 ${{paper.title}}</a>
                            <div style="font-size: 0.82rem; color: #64748B; margin-top: 6px; display: flex; flex-wrap: wrap; gap: 8px; align-items: center;">
                                <span><b>Authors:</b> ${{paper.authors}}</span>
                                <span>•</span>
                                <span><b>Journal:</b> ${{paper.journal}} (${{paper.pub_date}})</span>
                                <span>•</span>
                                <span><b>PMID:</b> <a href="${{paper.url}}" target="_blank" rel="noopener noreferrer" style="color:#2563EB; font-weight:700;">${{paper.pmid}}</a></span>
                            </div>
                        </div>`;
                    }});

                    const totalMsg = pubmedInfo.totalCount > 0 ? `all ${{pubmedInfo.totalCount.toLocaleString()}} PubMed papers` : `all papers`;
                    pubHtml += `
                    <div style="text-align: right; margin-top: 6px;">
                        <a href="${{pubmedSearchUrl}}" target="_blank" rel="noopener noreferrer" style="font-size: 12px; font-weight: 700; color: #2563EB; text-decoration: none;">
                            🔍 View ${{totalMsg}} for "${{symbol}}" ↗
                        </a>
                    </div>`;
                    pubContainer.innerHTML = pubHtml;
                }} else if (pubmedInfo.error) {{
                    const retryBtnHtml = `<button onclick="renderNcbiGeneDetails('${{symbol}}')" style="margin-top:10px; padding:6px 14px; background:#2563EB; color:#FFF; font-weight:700; border:none; border-radius:6px; cursor:pointer; font-size:12px; box-shadow:0 1px 2px rgba(0,0,0,0.1);">🔄 Retry NIH Query</button>`;
                    const rateLimitMsg = pubmedInfo.rateLimited 
                        ? "NCBI API rate limit reached (too many requests in a short period). Please wait a moment and click Retry."
                        : "NIH PubMed connection temporarily unavailable or restricted by network/browser policies.";
                    pubContainer.innerHTML = `
                    <div style="padding:16px; background:#FEF2F2; border-radius:8px; border:1px solid #FECDD3; text-align:center;">
                        <p style="color:#DC2626; font-size:13px; font-weight:700; margin:0 0 6px;">⚠️ ${{rateLimitMsg}}</p>
                        <p style="color:#64748B; font-size:12px; margin:0 0 8px;">You can retry the query or inspect PubMed publications directly in a new tab:</p>
                        <div style="display:flex; justify-content:center; gap:10px; margin-top:8px;">
                            ${{retryBtnHtml}}
                            <a href="${{pubmedSearchUrl}}" target="_blank" rel="noopener noreferrer" style="display:inline-block; margin-top:10px; padding:6px 14px; background:#475569; color:#FFF; font-weight:700; border-radius:6px; text-decoration:none; font-size:12px; line-height:20px;">🔍 Open in PubMed ↗</a>
                        </div>
                    </div>`;
                }} else {{
                    pubContainer.innerHTML = `
                    <div style="padding:20px; background:#F8FAFC; border-radius:8px; border:1px dashed #CBD5E1; text-align:center;">
                        <p style="color:#64748B; margin:0 0 10px; font-size:13px;">No recent indexed PubMed papers found directly matching <b>${{symbol}}</b>.</p>
                        <a href="${{pubmedSearchUrl}}" target="_blank" rel="noopener noreferrer" style="display:inline-block; padding:8px 14px; background:#3B82F6; color:#FFF; font-weight:700; border-radius:6px; text-decoration:none; font-size:13px;">🔍 Search PubMed directly for "${{symbol}}" ↗</a>
                    </div>`;
                }}
            }}
        }}

        async function renderNcbiGeneDetails(symbol) {{
            if (!symbol) {{
                const geneTitle = document.getElementById('ncbi-gene-title');
                if (geneTitle) geneTitle.innerHTML = `🧬 NCBI Gene Details: <span style="color:#64748B;">No target selected</span>`;
                const officialName = document.getElementById('ncbi-official-name');
                if (officialName) officialName.innerHTML = `<b>Official Name:</b> <i>No splicing targets meet current thresholds.</i>`;
                const meta = document.getElementById('ncbi-meta');
                if (meta) meta.innerHTML = `<b>NCBI Gene ID:</b> - | <b>Map Location:</b> -`;
                const summaryDesc = document.getElementById('ncbi-summary-desc');
                if (summaryDesc) summaryDesc.textContent = `No active significant splicing targets found under current threshold cutoffs. Adjust ΔPSI or FDR sliders to view targets.`;
                const pubElem = document.getElementById('pubmed-papers-container');
                if (pubElem) pubElem.innerHTML = `<p style="color:#64748B;"><i>No target gene selected.</i></p>`;
                return;
            }}

            const upper = symbol.trim().toUpperCase();
            activeGeneQuery = upper;

            // 1. Instant display from in-memory session cache if already fetched in this session
            if (liveGeneDataCache.has(upper)) {{
                displayNcbiData(upper, liveGeneDataCache.get(upper));
                return;
            }}

            // 2. Active loading UI state while fetching live
            const geneTitle = document.getElementById('ncbi-gene-title');
            if (geneTitle) {{
                geneTitle.innerHTML = `🧬 NCBI Gene Details: <code style="color:#2563EB;">${{upper}}</code> <span style="font-size:12px; color:#3B82F6; font-weight:600;">(Fetching live from NIH NCBI...)</span>`;
            }}
            const officialName = document.getElementById('ncbi-official-name');
            if (officialName) {{
                officialName.innerHTML = `<b>Official Name:</b> <i>Connecting to NIH NCBI E-utilities API...</i>`;
            }}
            const meta = document.getElementById('ncbi-meta');
            if (meta) {{
                meta.innerHTML = `<b>NCBI Gene ID:</b> <code>Loading...</code> | <b>Map Location:</b> Loading...`;
            }}
            const summaryDesc = document.getElementById('ncbi-summary-desc');
            if (summaryDesc) {{
                summaryDesc.innerHTML = `<span style="color:#64748B; font-style:italic;">🔄 Fetching official NCBI gene records & chromosomal location in real-time...</span>`;
            }}
            const pubElem = document.getElementById('pubmed-papers-container');
            if (pubElem) {{
                pubElem.innerHTML = `
                <div style="padding:22px; background:#F8FAFC; border-radius:8px; border:1px dashed #CBD5E1; text-align:center;">
                    <div style="font-size:14px; font-weight:700; color:#1E40AF; margin-bottom:4px;">🔄 Querying PubMed in real-time for ${{upper}}...</div>
                    <p style="color:#64748B; margin:0; font-size:12px;">Fetching latest peer-reviewed literature via NIH PubMed E-utilities API.</p>
                </div>`;
            }}

            // 3. Sequenced live API query to NCBI Gene and PubMed (no burst collision)
            const ncbiResult = await fetchNcbiGene(upper);
            if (activeGeneQuery !== upper) return; // Prevent race condition if user switched gene
            const pubmedResult = await fetchPubMedLiterature(upper);
            if (activeGeneQuery !== upper) return; // Prevent race condition if user switched gene

            const combinedData = {{
                ncbi: ncbiResult,
                pubmed: pubmedResult
            }};

            // Only cache in session memory if query completed without error!
            if (!pubmedResult.error) {{
                liveGeneDataCache.set(upper, combinedData);
            }}
            displayNcbiData(upper, combinedData);
        }}

        function updateNcbiDropdown(splicingGeneList) {{
            if (!ncbiSelect && !sashimiGeneSelect) return;
            const uniqueGenes = [...new Set((splicingGeneList || []).filter(Boolean))];
            
            const prevVal = ncbiSelect ? ncbiSelect.value : (sashimiGeneSelect ? sashimiGeneSelect.value : "");
            
            [ncbiSelect, sashimiGeneSelect].forEach(sel => {{
                if (!sel) return;
                sel.innerHTML = '';
                if (!uniqueGenes.length) {{
                    const opt = document.createElement('option');
                    opt.value = "";
                    opt.textContent = "No splicing targets meeting thresholds";
                    sel.appendChild(opt);
                }} else {{
                    uniqueGenes.forEach(g => {{
                        const opt = document.createElement('option');
                        opt.value = g;
                        opt.textContent = g;
                        sel.appendChild(opt);
                    }});
                }}
            }});

            if (!uniqueGenes.length) {{
                handleMasterGeneSelection("");
                return;
            }}

            const chosen = (prevVal && uniqueGenes.includes(prevVal)) ? prevVal : uniqueGenes[0];
            if (ncbiSelect) ncbiSelect.value = chosen;
            if (sashimiGeneSelect) sashimiGeneSelect.value = chosen;
            if (chosen !== activeGeneQuery) {{
                handleMasterGeneSelection(chosen);
            }}
        }}

        function renderSashimiPlot(geneSymbol, eventIndex = 0) {{
            const sashimiDiv = document.getElementById('plotly-sashimi-div');
            if (!sashimiDiv || !window.Plotly) return;

            if (!geneSymbol) {{
                Plotly.react(sashimiDiv, [], {{
                    title: "<b>No active splicing target gene selected meeting current thresholds</b>",
                    paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC", height: 260
                }});
                const titleElem = document.getElementById('sashimi-title-text');
                if (titleElem) {{
                    titleElem.innerHTML = `<b>No Splicing Target Selected</b>`;
                }}
                if (sashimiEventSelect) sashimiEventSelect.style.display = 'none';
                if (sashimiEventSelectLabel) sashimiEventSelectLabel.style.display = 'none';
                return;
            }}

            const upper = (geneSymbol || '').trim().toUpperCase();
            const events = (sashimiEventsMap && sashimiEventsMap[upper]) || [];

            if (sashimiEventSelect) {{
                sashimiEventSelect.innerHTML = '';
                if (events.length > 0) {{
                    events.forEach((ev, idx) => {{
                        const opt = document.createElement('option');
                        opt.value = idx;
                        const sign = ev.delta_psi >= 0 ? '+' : '';
                        const coordShort = (ev.coordinates || '').split(':')[1] || ev.coordinates || 'N/A';
                        opt.textContent = `Event ${{idx + 1}}: ${{ev.event_type}} (${{coordShort}}) [ΔPSI=${{sign}}${{parseFloat(ev.delta_psi).toFixed(2)}}]`;
                        sashimiEventSelect.appendChild(opt);
                    }});
                    if (events.length > 1) {{
                        const allOpt = document.createElement('option');
                        allOpt.value = -1;
                        allOpt.textContent = `All Events of ${{geneSymbol}} (${{events.length}} events)`;
                        sashimiEventSelect.appendChild(allOpt);
                    }}
                    sashimiEventSelect.value = eventIndex;
                    sashimiEventSelect.disabled = false;
                }} else {{
                    const opt = document.createElement('option');
                    opt.value = 0;
                    opt.textContent = `Event 1: SE (Primary)`;
                    sashimiEventSelect.appendChild(opt);
                    sashimiEventSelect.disabled = true;
                }}
            }}

            const evIdx = parseInt(eventIndex !== undefined && eventIndex !== null ? eventIndex : 0, 10);

            // Multi-Event Stacked Genomic Overview when 'All Events' (evIdx === -1) is selected
            if (evIdx === -1 && events.length > 1) {{
                const validEvs = events.filter(ev => ev && ev.valid && Array.isArray(ev.nums) && ev.nums.length >= 6);
                if (!validEvs.length) {{
                    Plotly.react(sashimiDiv, [], {{
                        title: `<b>Genomic exon coordinates incomplete across events for ${{geneSymbol}}</b>`,
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC",
                        xaxis: {{ showgrid: false, showticklabels: false }},
                        yaxis: {{ showgrid: false, showticklabels: false }},
                        height: 260
                    }});
                    return;
                }}

                const primaryChrom = validEvs[0].chrom || "chr1";
                const sameChromEvs = validEvs.filter(ev => (ev.chrom || "chr1") === primaryChrom);
                const multiShapes = [];
                const multiTraces = [];
                const tickVals = [];
                const tickTexts = [];
                let globalMin = Infinity;
                let globalMax = -Infinity;

                function addMultiBox(x0, x1, y_c, h, col, label, tip) {{
                    if (x0 < globalMin) globalMin = x0;
                    if (x1 > globalMax) globalMax = x1;
                    multiShapes.push({{
                        type: "rect",
                        x0: x0, x1: x1,
                        y0: y_c - h / 2, y1: y_c + h / 2,
                        fillcolor: col,
                        line: {{ color: "#0F172A", width: 1.3 }},
                        layer: "above"
                    }});
                    multiTraces.push({{
                        x: [(x0 + x1) / 2], y: [y_c],
                        mode: "markers", marker: {{ size: 1, color: "rgba(0,0,0,0)" }},
                        name: label, showlegend: false,
                        hovertemplate: (tip || `<b>${{label}}</b><br>Coords: ${{primaryChrom}}:${{x0.toLocaleString()}}-${{x1.toLocaleString()}}`) + "<extra></extra>"
                    }});
                }}

                sameChromEvs.forEach((ev, idx) => {{
                    const y_c = (sameChromEvs.length - 1 - idx) * 3.0;
                    const evType = (ev.event_type || "SE").toUpperCase();
                    const dpsiVal = parseFloat(ev.delta_psi || 0);
                    const sgn = dpsiVal >= 0 ? "+" : "";
                    const incC = ev.inc_counts || 0;
                    const excC = ev.exc_counts || 0;
                    const evNums = ev.nums || [];
                    const evMin = Math.min(...evNums);
                    const evMax = Math.max(...evNums);
                    if (evMin < globalMin) globalMin = evMin;
                    if (evMax > globalMax) globalMax = evMax;

                    tickVals.push(y_c);
                    tickTexts.push(`<b>E${{idx + 1}}: ${{evType}} (${{sgn}}${{dpsiVal.toFixed(2)}})</b>`);

                    multiTraces.push({{
                        x: [evMin, evMax], y: [y_c, y_c], mode: "lines",
                        line: {{ color: "#94A3B8", width: 2, dash: "dash" }},
                        hoverinfo: "skip", showlegend: false
                    }});

                    if (evType === "MXE" && evNums.length >= 8) {{
                        const ex1 = ev.ex1 || [evNums[0], evNums[1]];
                        const ex2a = ev.ex2a || [evNums[2], evNums[3]];
                        const ex2b = ev.ex2b || [evNums[4], evNums[5]];
                        const ex3 = ev.ex3 || [evNums[6], evNums[7]];
                        addMultiBox(ex1[0], ex1[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Exon 1`);
                        addMultiBox(ex2a[0], ex2a[1], y_c, 0.8, "#EF4444", `E${{idx + 1}} Exon 2A`);
                        addMultiBox(ex2b[0], ex2b[1], y_c, 0.8, "#9333EA", `E${{idx + 1}} Exon 2B`);
                        addMultiBox(ex3[0], ex3[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Exon 3`);
                    }} else if (evType === "RI") {{
                        const ex1 = ev.ex1 || [evNums[0], evNums[1]];
                        const ex3 = ev.ex3 || [evNums[4], evNums[5]];
                        const ri = ev.ri_intron || [Math.min(ex1[1], ex3[0]), Math.max(ex1[1], ex3[0])];
                        addMultiBox(ex1[0], ex1[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Upstream Exon`);
                        addMultiBox(ri[0], ri[1], y_c, 0.5, "#F59E0B", `E${{idx + 1}} Retained Intron`);
                        addMultiBox(ex3[0], ex3[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Downstream Exon`);
                    }} else if (evType === "A5SS" || evType === "A3SS") {{
                        const flk = ev.ex_flank || [evNums[0], evNums[1]];
                        const core = ev.ex_core || [evNums[4], evNums[5]];
                        const ext = ev.ex_ext || [evNums[2], evNums[3]];
                        addMultiBox(flk[0], flk[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Flanking Exon`);
                        addMultiBox(core[0], core[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Core Exon`);
                        addMultiBox(ext[0], ext[1], y_c, 0.8, "#EF4444", `E${{idx + 1}} Alt Splice Extension`);
                    }} else {{
                        const ex1 = ev.ex1 || [evNums[0], evNums[1]];
                        const ex2 = ev.ex2 || [evNums[2], evNums[3]];
                        const ex3 = ev.ex3 || [evNums[4], evNums[5]];
                        addMultiBox(ex1[0], ex1[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Exon 1`);
                        addMultiBox(ex2[0], ex2[1], y_c, 0.8, "#EF4444", `E${{idx + 1}} Alt Exon 2`);
                        addMultiBox(ex3[0], ex3[1], y_c, 0.8, "#2563EB", `E${{idx + 1}} Exon 3`);
                    }}

                    multiTraces.push({{
                        x: [(evMin + evMax) / 2], y: [y_c + 0.85],
                        mode: "text",
                        text: [`${{evType}} | Inc: ${{incC}} / Skip: ${{excC}} (ΔPSI=${{sgn}}${{dpsiVal.toFixed(2)}})`],
                        textposition: "top center",
                        textfont: {{ color: dpsiVal >= 0 ? "#1D4ED8" : "#BE123C", size: 11, family: "Arial Bold" }},
                        showlegend: false, hoverinfo: "skip"
                    }});
                }});

                const titleElemMulti = document.getElementById('sashimi-title-text');
                if (titleElemMulti) {{
                    titleElemMulti.innerHTML = `<b>${{geneSymbol}} Multi-Event Stacked Genomic Overview</b> (${{sameChromEvs.length}} events on ${{primaryChrom}})`;
                }}

                const multiHeight = Math.max(380, sameChromEvs.length * 120 + 100);
                Plotly.newPlot(sashimiDiv, multiTraces, {{
                    title: null,
                    xaxis: {{
                        title: `<b>Genomic Coordinate (${{primaryChrom}})</b>`,
                        range: [globalMin - 250, globalMax + 250],
                        showgrid: true, gridcolor: "#F1F5F9", tickformat: ",d"
                    }},
                    yaxis: {{
                        automargin: true, showticklabels: true,
                        tickvals: tickVals, ticktext: tickTexts,
                        range: [-1.8, (sameChromEvs.length - 1) * 3.0 + 2.2],
                        showgrid: false
                    }},
                    plot_bgcolor: "#FFFFFF", paper_bgcolor: "#FFFFFF",
                    showlegend: false,
                    margin: {{ l: 190, r: 40, t: 30, b: 45 }},
                    height: multiHeight,
                    shapes: multiShapes
                }}, {{ responsive: true, displayModeBar: false }});
                return;
            }}

            let info = (evIdx >= 0 && events.length > evIdx ? events[evIdx] : (events.length > 0 ? events[0] : null)) || 
                       (sashimiGeneData && (sashimiGeneData[upper] || sashimiGeneData[geneSymbol])) || 
                       (rawGeneData && rawGeneData.find(g => (g.geneSymbol || '').toUpperCase() === upper));

            if (!info) {{
                info = {{ gene_symbol: geneSymbol, event_type: "SE", coordinates: "N/A", delta_psi: 0.0, inc_counts: 0, exc_counts: 0 }};
            }}

            const symbol = info.gene_symbol || geneSymbol;
            const eventType = (info.event_type || "SE").toUpperCase();
            const deltaPsi = parseFloat(info.delta_psi !== undefined && info.delta_psi !== null ? info.delta_psi : 0.0);

            // Update title text below the plot
            const titleElem = document.getElementById('sashimi-title-text');
            if (titleElem) {{
                const sign = deltaPsi >= 0 ? '+' : '';
                const evNumText = evIdx === -1
                    ? ` [All ${{events.length}} Events]` 
                    : (events.length > 1 ? ` [Event ${{evIdx + 1}} of ${{events.length}}]` : '');
                titleElem.innerHTML = `<b>${{symbol}} Exon Structure & Splicing Sashimi Plot${{evNumText}}</b> (${{eventType}} | ΔPSI = ${{sign}}${{deltaPsi.toFixed(2)}})`;
            }}

            const inc_counts = (info.inc_counts !== undefined && info.inc_counts !== null) ? info.inc_counts : 0;
            const exc_counts = (info.exc_counts !== undefined && info.exc_counts !== null) ? info.exc_counts : 0;

            let chrom = info.chrom || "chr1";
            let nums = info.nums || [];
            if (!nums || nums.length === 0) {{
                const coords = (info.coordinates || "").trim();
                const parts = coords.split(":");
                let coordClean = coords;
                if (parts.length >= 2) {{
                    const rawChr = parts[0].trim();
                    if (rawChr) {{
                        chrom = /^([0-9]+|[XYM]|MT)$/i.test(rawChr) ? "chr" + rawChr : rawChr;
                    }}
                    coordClean = parts.slice(1).join(":");
                }}
                nums = (coordClean.match(/\\d+/g) || []).map(Number);
            }}

            // Strict coordinate completeness validation without fabrication
            if (eventType === "MXE") {{
                if (!nums || nums.length < 8) {{
                    Plotly.react(sashimiDiv, [], {{
                        title: `<b>Genomic exon coordinates incomplete for ${{symbol}} (MXE)</b><br><span style="color:#DC2626; font-size:12px;">Found ${{nums ? nums.length : 0}}/8 coordinates. MXE requires 8 coordinates (upstream, 1st exon, 2nd exon, downstream).</span><br><span style="color:#64748B; font-size:11px;">Provided coordinates: ${{info.coordinates || 'N/A'}}</span>`,
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC",
                        xaxis: {{ showgrid: false, showticklabels: false }},
                        yaxis: {{ showgrid: false, showticklabels: false }},
                        height: 260
                    }});
                    return;
                }}
            }} else if (eventType === "A5SS" || eventType === "A3SS") {{
                if (!nums || nums.length < 6 || (nums[3] - nums[2]) <= (nums[5] - nums[4])) {{
                    const reason = (!nums || nums.length < 6)
                        ? `Found ${{nums ? nums.length : 0}}/6 coordinates. Flanking, long exon, and short exon coordinates required.`
                        : `Long exon (${{nums[3]-nums[2]}} bp) is not longer than short exon (${{nums[5]-nums[4]}} bp).`;
                    Plotly.react(sashimiDiv, [], {{
                        title: `<b>Genomic exon coordinates incomplete or inconsistent for ${{symbol}} (${{eventType}})</b><br><span style="color:#DC2626; font-size:12px;">${{reason}}</span><br><span style="color:#64748B; font-size:11px;">Provided coordinates: ${{info.coordinates || 'N/A'}}</span>`,
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC",
                        xaxis: {{ showgrid: false, showticklabels: false }},
                        yaxis: {{ showgrid: false, showticklabels: false }},
                        height: 260
                    }});
                    return;
                }}
            }} else {{
                if (!nums || nums.length < 6) {{
                    Plotly.react(sashimiDiv, [], {{
                        title: `<b>Genomic exon coordinates incomplete for ${{symbol}} (${{eventType}})</b><br><span style="color:#DC2626; font-size:12px;">Found ${{nums ? nums.length : 0}}/6 coordinates.</span><br><span style="color:#64748B; font-size:11px;">Provided coordinates: ${{info.coordinates || 'N/A'}}</span>`,
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC",
                        xaxis: {{ showgrid: false, showticklabels: false }},
                        yaxis: {{ showgrid: false, showticklabels: false }},
                        height: 260
                    }});
                    return;
                }}
            }}

            const color_constitutive = "#2563EB";
            const color_alt = "#EF4444";
            const color_retained = "#F59E0B";
            const color_mxe_b = "#9333EA";
            const color_inc_arc = "#10B981";
            const color_exc_arc = "#8B5CF6";

            const shapes = [];
            const traces = [];

            function addBox(x0, x1, y_c, h, col, name, tip) {{
                shapes.push({{
                    type: "rect",
                    x0: x0, x1: x1,
                    y0: y_c - h/2, y1: y_c + h/2,
                    fillcolor: col,
                    line: {{ color: "#0F172A", width: 1.5 }},
                    layer: "above"
                }});
                traces.push({{
                    x: [(x0 + x1) / 2], y: [y_c],
                    mode: "markers", marker: {{ size: 1, color: "rgba(0,0,0,0)" }},
                    name: name,
                    hovertemplate: (tip || `<b>${{name}}</b><br>Coords: ${{chrom}}:${{x0.toLocaleString()}}-${{x1.toLocaleString()}} (${{(x1-x0).toLocaleString()}} bp)`) + "<extra></extra>"
                }});
            }}

            let x_min = 0;
            let x_max = 1000;
            let tick_inc = `Inclusion Isoform (${{eventType}})`;
            let tick_exc = `Exclusion Isoform`;

            if (eventType === "RI") {{
                const ex1 = info.ex1 || [nums[0], nums[1]];
                const ex3 = info.ex3 || [nums[4], nums[5]];
                const intron = info.ri_intron || [Math.min(ex1[1], ex3[0]), Math.max(ex1[1], ex3[0])];
                x_min = Math.min(ex1[0], ex3[0]) - 250;
                x_max = Math.max(ex1[1], ex3[1]) + 250;
                tick_inc = "Inclusion (Retained Intron)";
                tick_exc = "Exclusion (Spliced Intron)";

                traces.push({{ x: [ex1[0], ex3[1]], y: [2, 2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});
                traces.push({{ x: [ex1[0], ex3[1]], y: [-2, -2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});

                addBox(ex1[0], ex1[1], 2, 0.8, color_constitutive, "Exon 1 (Upstream)");
                addBox(intron[0], intron[1], 2, 0.5, color_retained, "Retained Intron Block", `<b>Retained Intron Block</b><br>Span: ${{chrom}}:${{intron[0].toLocaleString()}}-${{intron[1].toLocaleString()}}<br>Status: Intron retained in mRNA`);
                addBox(ex3[0], ex3[1], 2, 0.8, color_constitutive, "Exon 2 (Downstream)");

                traces.push({{
                    x: [(intron[0] + intron[1]) / 2], y: [2.7],
                    mode: "text", text: [`Retained Intron Reads: ${{inc_counts}}`],
                    textposition: "top center", textfont: {{ color: "#D97706", size: 12, family: "Arial Black" }},
                    name: "Intron Retention Signal"
                }});

                addBox(ex1[0], ex1[1], -2, 0.8, color_constitutive, "Exon 1 (Upstream)");
                addBox(ex3[0], ex3[1], -2, 0.8, color_constitutive, "Exon 2 (Downstream)");

                const mid_ri = (ex1[1] + ex3[0]) / 2;
                traces.push({{
                    x: [ex1[1], mid_ri, ex3[0]], y: [-2.4, -3.5, -2.4],
                    mode: "lines+text", line: {{ color: color_exc_arc, width: 3.5 }},
                    text: ["", `Spliced Intron Reads: ${{exc_counts}}`, ""],
                    textposition: "bottom center", textfont: {{ color: color_exc_arc, size: 11, family: "Arial Bold" }},
                    name: "Spliced Junction Arc"
                }});

            }} else if (eventType === "MXE") {{
                const ex1 = info.ex1 || [nums[0], nums[1]];
                const ex2a = info.ex2a || [nums[2], nums[3]];
                const ex2b = info.ex2b || [nums[4], nums[5]];
                const ex3 = info.ex3 || [nums[6], nums[7]];
                const isMinus = (info.strand === '-') || String(info.coordinates || '').trim().endsWith(':-');
                const incEx = isMinus ? ex2b : ex2a;
                const excEx = isMinus ? ex2a : ex2b;
                const incShort = isMinus ? "2B" : "2A";
                const excShort = isMinus ? "2A" : "2B";
                const incBoxLbl = isMinus ? "Exon 2B (5'-Proximal, - Strand)" : "Exon 2A (Isoform 1)";
                const excBoxLbl = isMinus ? "Exon 2A (3'-Distal, - Strand)" : "Exon 2B (Isoform 2)";

                x_min = Math.min(ex1[0], ex2a[0], ex2b[0], ex3[0]) - 250;
                x_max = Math.max(ex1[1], ex2a[1], ex2b[1], ex3[1]) + 250;
                tick_inc = isMinus ? "Inclusion (Exon 2B, - Strand)" : "Inclusion (Exon 2A)";
                tick_exc = isMinus ? "Exclusion (Exon 2A, - Strand)" : "Exclusion (Exon 2B)";

                traces.push({{ x: [ex1[0], ex3[1]], y: [2, 2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});
                traces.push({{ x: [ex1[0], ex3[1]], y: [-2, -2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});

                // Top Track: Inclusion Isoform (rMATS IJC / IncLevel)
                addBox(ex1[0], ex1[1], 2, 0.8, color_constitutive, "Exon 1");
                addBox(incEx[0], incEx[1], 2, 0.8, color_alt, incBoxLbl);
                addBox(ex3[0], ex3[1], 2, 0.8, color_constitutive, "Exon 3");

                const mid_1_inc = (ex1[1] + incEx[0]) / 2;
                traces.push({{
                    x: [ex1[1], mid_1_inc, incEx[0]], y: [2.4, 3.2, 2.4],
                    mode: "lines+text", line: {{ color: color_inc_arc, width: 3 }},
                    text: ["", `Exon ${{incShort}} Reads: ${{inc_counts}}`, ""],
                    textposition: "top center", name: `Junction 1 -> ${{incShort}}`
                }});
                const mid_inc_3 = (incEx[1] + ex3[0]) / 2;
                traces.push({{
                    x: [incEx[1], mid_inc_3, ex3[0]], y: [2.4, 3.2, 2.4],
                    mode: "lines", line: {{ color: color_inc_arc, width: 3 }},
                    name: `Junction ${{incShort}} -> 3`
                }});

                // Bottom Track: Skipping Isoform (rMATS SJC)
                addBox(ex1[0], ex1[1], -2, 0.8, color_constitutive, "Exon 1");
                addBox(excEx[0], excEx[1], -2, 0.8, color_mxe_b, excBoxLbl);
                addBox(ex3[0], ex3[1], -2, 0.8, color_constitutive, "Exon 3");

                const mid_1_exc = (ex1[1] + excEx[0]) / 2;
                traces.push({{
                    x: [ex1[1], mid_1_exc, excEx[0]], y: [-2.4, -3.4, -2.4],
                    mode: "lines+text", line: {{ color: color_exc_arc, width: 3 }},
                    text: ["", `Exon ${{excShort}} Reads: ${{exc_counts}}`, ""],
                    textposition: "bottom center", name: `Junction 1 -> ${{excShort}}`
                }});
                const mid_exc_3 = (excEx[1] + ex3[0]) / 2;
                traces.push({{
                    x: [excEx[1], mid_exc_3, ex3[0]], y: [-2.4, -3.4, -2.4],
                    mode: "lines", line: {{ color: color_exc_arc, width: 3 }},
                    name: `Junction ${{excShort}} -> 3`
                }});

            }} else if (eventType === "A5SS") {{
                const ex_flank = info.ex_flank || [nums[0], nums[1]];
                const ex_long = info.ex_long || [nums[2], nums[3]];
                const ex_short = info.ex_short || [nums[4], nums[5]];
                let core = info.ex_core || [ex_short[0], ex_short[1]];
                let ext = info.ex_ext;
                if (!ext) {{
                    if (ex_long[0] === ex_short[0]) ext = [ex_short[1], ex_long[1]];
                    else if (ex_long[1] === ex_short[1]) ext = [ex_long[0], ex_short[0]];
                    else ext = [Math.min(ex_long[0], ex_short[0]), Math.max(ex_long[1], ex_short[1])];
                }}
                x_min = Math.min(ex_flank[0], ex_long[0]) - 250;
                x_max = Math.max(ex_flank[1], ex_long[1]) + 250;
                tick_inc = "Long Isoform (Distal 5' Donor)";
                tick_exc = "Short Isoform (Proximal 5' Donor)";

                traces.push({{ x: [Math.min(core[0], ex_flank[0]), Math.max(core[1], ex_flank[1])], y: [2, 2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});
                traces.push({{ x: [Math.min(core[0], ex_flank[0]), Math.max(core[1], ex_flank[1])], y: [-2, -2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});

                addBox(core[0], core[1], 2, 0.8, color_constitutive, "Core Exon");
                addBox(ext[0], ext[1], 2, 0.8, color_alt, "Alt 5' Extension", `<b>Alternative 5' Extension</b><br>Span: ${{chrom}}:${{ext[0].toLocaleString()}}-${{ext[1].toLocaleString()}}<br>Distal splice donor`);
                addBox(ex_flank[0], ex_flank[1], 2, 0.8, color_constitutive, "Flanking Exon");

                const junc_long_x = ex_flank[0] > Math.max(core[1], ext[1]) ? Math.max(core[1], ext[1]) : Math.min(core[0], ext[0]);
                const junc_flank_x = ex_flank[0] > Math.max(core[1], ext[1]) ? ex_flank[0] : ex_flank[1];
                const mid_long = (junc_long_x + junc_flank_x) / 2;
                traces.push({{
                    x: [junc_long_x, mid_long, junc_flank_x], y: [2.4, 3.3, 2.4],
                    mode: "lines+text", line: {{ color: color_inc_arc, width: 3 }},
                    text: ["", `Long 5' Reads: ${{inc_counts}}`, ""],
                    textposition: "top center", name: "Distal 5' Splice Junction"
                }});

                addBox(core[0], core[1], -2, 0.8, color_constitutive, "Core Exon");
                addBox(ex_flank[0], ex_flank[1], -2, 0.8, color_constitutive, "Flanking Exon");

                const junc_short_x = ex_flank[0] > core[1] ? core[1] : core[0];
                const mid_short = (junc_short_x + junc_flank_x) / 2;
                traces.push({{
                    x: [junc_short_x, mid_short, junc_flank_x], y: [-2.4, -3.4, -2.4],
                    mode: "lines+text", line: {{ color: color_exc_arc, width: 3 }},
                    text: ["", `Short 5' Reads: ${{exc_counts}}`, ""],
                    textposition: "bottom center", name: "Proximal 5' Splice Junction"
                }});

            }} else if (eventType === "A3SS") {{
                const ex_flank = info.ex_flank || [nums[0], nums[1]];
                const ex_long = info.ex_long || [nums[2], nums[3]];
                const ex_short = info.ex_short || [nums[4], nums[5]];
                let core = info.ex_core || [ex_short[0], ex_short[1]];
                let ext = info.ex_ext;
                if (!ext) {{
                    if (ex_long[0] === ex_short[0]) ext = [ex_short[1], ex_long[1]];
                    else if (ex_long[1] === ex_short[1]) ext = [ex_long[0], ex_short[0]];
                    else ext = [Math.min(ex_long[0], ex_short[0]), Math.max(ex_long[1], ex_short[1])];
                }}
                x_min = Math.min(ex_flank[0], ex_long[0]) - 250;
                x_max = Math.max(ex_flank[1], ex_long[1]) + 250;
                tick_inc = "Long Isoform (Proximal 3' Acceptor)";
                tick_exc = "Short Isoform (Distal 3' Acceptor)";

                traces.push({{ x: [Math.min(core[0], ex_flank[0]), Math.max(core[1], ex_flank[1])], y: [2, 2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});
                traces.push({{ x: [Math.min(core[0], ex_flank[0]), Math.max(core[1], ex_flank[1])], y: [-2, -2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});

                addBox(ex_flank[0], ex_flank[1], 2, 0.8, color_constitutive, "Flanking Exon");
                addBox(ext[0], ext[1], 2, 0.8, color_alt, "Alt 3' Extension", `<b>Alternative 3' Extension</b><br>Span: ${{chrom}}:${{ext[0].toLocaleString()}}-${{ext[1].toLocaleString()}}<br>Proximal splice acceptor`);
                addBox(core[0], core[1], 2, 0.8, color_constitutive, "Core Exon");

                const junc_long_x = Math.min(core[0], ext[0]) > ex_flank[1] ? Math.min(core[0], ext[0]) : Math.max(core[1], ext[1]);
                const junc_flank_x = Math.min(core[0], ext[0]) > ex_flank[1] ? ex_flank[1] : ex_flank[0];
                const mid_long = (junc_long_x + junc_flank_x) / 2;
                traces.push({{
                    x: [junc_flank_x, mid_long, junc_long_x], y: [2.4, 3.3, 2.4],
                    mode: "lines+text", line: {{ color: color_inc_arc, width: 3 }},
                    text: ["", `Long 3' Reads: ${{inc_counts}}`, ""],
                    textposition: "top center", name: "Proximal 3' Splice Junction"
                }});

                addBox(ex_flank[0], ex_flank[1], -2, 0.8, color_constitutive, "Flanking Exon");
                addBox(core[0], core[1], -2, 0.8, color_constitutive, "Core Exon");

                const junc_short_x = core[0] > ex_flank[1] ? core[0] : core[1];
                const mid_short = (junc_flank_x + junc_short_x) / 2;
                traces.push({{
                    x: [junc_flank_x, mid_short, junc_short_x], y: [-2.4, -3.4, -2.4],
                    mode: "lines+text", line: {{ color: color_exc_arc, width: 3 }},
                    text: ["", `Short 3' Reads: ${{exc_counts}}`, ""],
                    textposition: "bottom center", name: "Distal 3' Splice Junction"
                }});

            }} else {{
                // Default: SE (Skipped Exon / Cassette Exon)
                const ex1 = info.ex1 || [nums[0], nums[1]];
                const ex2 = info.ex2 || [nums[2], nums[3]];
                const ex3 = info.ex3 || [nums[4], nums[5]];
                x_min = Math.min(ex1[0], ex2[0], ex3[0]) - 250;
                x_max = Math.max(ex1[1], ex2[1], ex3[1]) + 250;
                tick_inc = "Inclusion Isoform (Exon Included)";
                tick_exc = "Exclusion Isoform (Exon Skipped)";

                traces.push({{ x: [ex1[0], ex3[1]], y: [2, 2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});
                traces.push({{ x: [ex1[0], ex3[1]], y: [-2, -2], mode: "lines", line: {{ color: "#94A3B8", width: 2, dash: "dash" }}, hoverinfo: "skip", showlegend: false }});

                addBox(ex1[0], ex1[1], 2, 0.8, color_constitutive, "Upstream Exon 1");
                addBox(ex2[0], ex2[1], 2, 0.8, color_alt, "Alternative Skipped Exon 2", "<b>Alternative Skipped Exon</b><br>Cassette exon included in dominant isoform");
                addBox(ex3[0], ex3[1], 2, 0.8, color_constitutive, "Downstream Exon 3");

                const mid_1 = (ex1[1] + ex2[0]) / 2;
                traces.push({{
                    x: [ex1[1], mid_1, ex2[0]], y: [2.4, 3.2, 2.4],
                    mode: "lines+text", line: {{ color: color_inc_arc, width: 3 }},
                    text: ["", `Inclusion J1: ${{inc_counts}}`, ""],
                    textposition: "top center", name: "Inclusion Junction J1"
                }});
                const mid_2 = (ex2[1] + ex3[0]) / 2;
                traces.push({{
                    x: [ex2[1], mid_2, ex3[0]], y: [2.4, 3.2, 2.4],
                    mode: "lines", line: {{ color: color_inc_arc, width: 3 }},
                    name: "Inclusion Junction J2"
                }});

                addBox(ex1[0], ex1[1], -2, 0.8, color_constitutive, "Upstream Exon 1");
                addBox(ex3[0], ex3[1], -2, 0.8, color_constitutive, "Downstream Exon 3");

                const mid_exc = (ex1[1] + ex3[0]) / 2;
                traces.push({{
                    x: [ex1[1], mid_exc, ex3[0]], y: [-2.4, -3.5, -2.4],
                    mode: "lines+text", line: {{ color: color_exc_arc, width: 3 }},
                    text: ["", `Exclusion J3 (Skipping): ${{exc_counts}}`, ""],
                    textposition: "bottom center", name: "Exclusion Junction J3 (Skipping)"
                }});
            }}

            const layout = {{
                title: null,
                xaxis: {{
                    title: `<b>Genomic Coordinate (${{chrom}})</b>`,
                    range: [x_min, x_max], showgrid: true, gridcolor: "#F1F5F9",
                    tickformat: ",d"
                }},
                yaxis: {{
                    automargin: true,
                    showticklabels: true,
                    tickvals: [2, -2],
                    ticktext: [`<b>${{tick_inc}}</b>`, `<b>${{tick_exc}}</b>`],
                    range: [-4.8, 4.8], showgrid: false
                }},
                plot_bgcolor: "#FFFFFF",
                paper_bgcolor: "#FFFFFF",
                showlegend: true,
                legend: {{ orientation: "h", yanchor: "bottom", y: 1.02, xanchor: "right", x: 1, font: {{ size: 11 }} }},
                margin: {{ l: 180, r: 40, t: 40, b: 40 }},
                height: 380,
                shapes: shapes
            }};

            Plotly.newPlot(sashimiDiv, traces, layout, {{ responsive: true, displayModeBar: false }});
        }}

        function renderReplicateProfile(geneSymbol, eventIndex = 0) {{
            const psiDiv = document.getElementById('plotly-replicate-psi-div');
            const readsDiv = document.getElementById('plotly-replicate-reads-div');
            const tbody = document.getElementById('replicate-table-body');
            const kpiCtrl = document.getElementById('rep-kpi-ctrl-psi');
            const kpiTreat = document.getElementById('rep-kpi-treat-psi');
            const kpiDelta = document.getElementById('rep-kpi-delta-psi');
            const kpiConc = document.getElementById('rep-kpi-concordance');
            const kpiFdr = document.getElementById('rep-kpi-fdr-text');

            if (!geneSymbol) {{
                if (kpiCtrl) kpiCtrl.textContent = "-";
                if (kpiTreat) kpiTreat.textContent = "-";
                if (kpiDelta) kpiDelta.textContent = "-";
                if (kpiConc) kpiConc.innerHTML = "-";
                if (kpiFdr) kpiFdr.textContent = "No target selected";
                if (tbody) tbody.innerHTML = `<tr><td colspan="7" style="text-align:center; color:#64748B; padding:16px;">No splicing target selected under current cutoffs.</td></tr>`;
                if (psiDiv && window.Plotly) Plotly.react(psiDiv, [], {{ title: "<b>No active splicing target selected</b>", height: 300, paper_bgcolor: "#FFFFFF", plot_bgcolor: "#FFFFFF" }});
                if (readsDiv && window.Plotly) Plotly.react(readsDiv, [], {{ title: "<b>No active splicing target selected</b>", height: 300, paper_bgcolor: "#FFFFFF", plot_bgcolor: "#FFFFFF" }});
                if (replicateEventSelect) replicateEventSelect.disabled = true;
                return;
            }}

            const upper = (geneSymbol || '').trim().toUpperCase();
            const events = (replicateProfilesMap && replicateProfilesMap[upper]) || [];

            if (replicateEventSelect) {{
                replicateEventSelect.innerHTML = '';
                if (events.length > 0) {{
                    events.forEach((ev, idx) => {{
                        const opt = document.createElement('option');
                        opt.value = idx;
                        const sign = ev.delta_psi >= 0 ? '+' : '';
                        const coordShort = (ev.coordinates || '').split(':')[1] || ev.coordinates || 'N/A';
                        opt.textContent = `Event ${{idx + 1}}: ${{ev.event_type}} (${{coordShort}}) [ΔPSI=${{sign}}${{parseFloat(ev.delta_psi).toFixed(2)}}]`;
                        replicateEventSelect.appendChild(opt);
                    }});
                    replicateEventSelect.value = (eventIndex >= 0 && eventIndex < events.length) ? eventIndex : 0;
                    replicateEventSelect.disabled = false;
                }} else {{
                    const opt = document.createElement('option');
                    opt.value = 0;
                    opt.textContent = `Event 1: SE (Primary)`;
                    replicateEventSelect.appendChild(opt);
                    replicateEventSelect.disabled = true;
                }}
            }}

            const evIdx = parseInt(eventIndex !== undefined && eventIndex !== null ? eventIndex : 0, 10);
            const curEvent = (evIdx >= 0 && events.length > evIdx) ? events[evIdx] : (events.length > 0 ? events[0] : null);

            if (!curEvent) {{
                if (kpiCtrl) kpiCtrl.textContent = "N/A";
                if (kpiTreat) kpiTreat.textContent = "N/A";
                if (kpiDelta) kpiDelta.textContent = "N/A";
                if (kpiConc) kpiConc.innerHTML = '<span class="badge" style="background:#F1F5F9; color:#64748B;">No Replicate Data</span>';
                if (kpiFdr) kpiFdr.textContent = "Replicate profile not available";
                if (tbody) tbody.innerHTML = `<tr><td colspan="7" style="text-align:center; color:#64748B; padding:16px;">Replicate-level raw junction profiles are pre-computed for Top 500 candidate targets. Raw reads for <b>${{geneSymbol}}</b> are available in pipeline CSV outputs.</td></tr>`;
                if (psiDiv && window.Plotly) Plotly.react(psiDiv, [], {{ title: `<b>Replicate data unavailable for ${{geneSymbol}}</b>`, height: 300 }});
                if (readsDiv && window.Plotly) Plotly.react(readsDiv, [], {{ title: `<b>Junction read depth unavailable for ${{geneSymbol}}</b>`, height: 300 }});
                return;
            }}

            // Update KPI cards
            const ctrlMean = curEvent.ctrl_mean_psi !== null && curEvent.ctrl_mean_psi !== undefined ? curEvent.ctrl_mean_psi : null;
            const treatMean = curEvent.treat_mean_psi !== null && curEvent.treat_mean_psi !== undefined ? curEvent.treat_mean_psi : null;
            const dpsi = curEvent.delta_psi !== null && curEvent.delta_psi !== undefined ? curEvent.delta_psi : 0;
            const sign = dpsi >= 0 ? '+' : '';

            if (kpiCtrl) kpiCtrl.textContent = ctrlMean !== null ? `${{(ctrlMean * 100).toFixed(1)}}% (${{ctrlMean.toFixed(3)}})` : 'N/A';
            if (kpiTreat) kpiTreat.textContent = treatMean !== null ? `${{(treatMean * 100).toFixed(1)}}% (${{treatMean.toFixed(3)}})` : 'N/A';
            if (kpiDelta) {{
                kpiDelta.textContent = `${{sign}}${{(dpsi * 100).toFixed(1)}}% (${{dpsi.toFixed(3)}})`;
                kpiDelta.style.color = dpsi >= 0 ? '#1D4ED8' : '#BE123C';
            }}
            if (kpiConc) {{
                const concText = curEvent.concordance || 'Consistent';
                const concBg = concText.includes('100%') ? '#F0FDF4' : '#EFF6FF';
                const concColor = concText.includes('100%') ? '#16A34A' : '#2563EB';
                const concBorder = concText.includes('100%') ? '#22C55E' : '#3B82F6';
                kpiConc.innerHTML = `<span class="badge" style="background:${{concBg}}; color:${{concColor}}; border:1px solid ${{concBorder}}; font-size:13px; font-weight:800;">${{concText}}</span>`;
            }}
            if (kpiFdr) {{
                const fdrVal = curEvent.as_fdr !== undefined && curEvent.as_fdr !== null ? Number(curEvent.as_fdr).toExponential(2) : 'N/A';
                const pVal = curEvent.as_pvalue !== undefined && curEvent.as_pvalue !== null ? Number(curEvent.as_pvalue).toExponential(2) : 'N/A';
                kpiFdr.innerHTML = `FDR: <b>${{fdrVal}}</b> | p-val: <code>${{pVal}}</code>`;
            }}

            // 1. Replicate PSI Bar Chart
            const ctrlSamples = curEvent.ctrl_samples || [];
            const treatSamples = curEvent.treat_samples || [];
            const allSamples = curEvent.all_samples || (ctrlSamples.concat(treatSamples));

            if (psiDiv && window.Plotly) {{
                const ctrlX = ctrlSamples.map(s => s.sample_id);
                const ctrlY = ctrlSamples.map(s => s.psi !== null && s.psi !== undefined ? s.psi : 0);
                const ctrlText = ctrlSamples.map(s => s.psi !== null && s.psi !== undefined ? `${{(s.psi * 100).toFixed(1)}}%` : 'N/A');

                const treatX = treatSamples.map(s => s.sample_id);
                const treatY = treatSamples.map(s => s.psi !== null && s.psi !== undefined ? s.psi : 0);
                const treatText = treatSamples.map(s => s.psi !== null && s.psi !== undefined ? `${{(s.psi * 100).toFixed(1)}}%` : 'N/A');

                const psiTraces = [
                    {{
                        x: ctrlX, y: ctrlY, text: ctrlText, textposition: 'outside',
                        type: 'bar', name: 'Control Replicates',
                        marker: {{ color: '#3B82F6', line: {{ color: '#1D4ED8', width: 1.5 }} }}
                    }},
                    {{
                        x: treatX, y: treatY, text: treatText, textposition: 'outside',
                        type: 'bar', name: 'Treatment Replicates',
                        marker: {{ color: '#F43F5E', line: {{ color: '#BE123C', width: 1.5 }} }}
                    }}
                ];

                const psiShapes = [];
                const psiAnnotations = [];
                if (ctrlMean !== null && ctrlSamples.length > 0) {{
                    psiShapes.push({{
                        type: 'line',
                        x0: -0.4, x1: ctrlSamples.length - 0.6,
                        y0: ctrlMean, y1: ctrlMean,
                        line: {{ color: '#1D4ED8', width: 2.5, dash: 'dash' }}
                    }});
                    psiAnnotations.push({{
                        x: (ctrlSamples.length - 1) / 2, y: Math.min(ctrlMean + 0.06, 1.05),
                        text: `Mean: ${{(ctrlMean * 100).toFixed(1)}}%`,
                        showarrow: false,
                        font: {{ size: 11, color: '#1D4ED8', weight: 'bold' }},
                        bgcolor: 'rgba(255,255,255,0.85)'
                    }});
                }}
                if (treatMean !== null && treatSamples.length > 0) {{
                    psiShapes.push({{
                        type: 'line',
                        x0: ctrlSamples.length - 0.4, x1: ctrlSamples.length + treatSamples.length - 0.6,
                        y0: treatMean, y1: treatMean,
                        line: {{ color: '#BE123C', width: 2.5, dash: 'dash' }}
                    }});
                    psiAnnotations.push({{
                        x: ctrlSamples.length + (treatSamples.length - 1) / 2, y: Math.min(treatMean + 0.06, 1.05),
                        text: `Mean: ${{(treatMean * 100).toFixed(1)}}%`,
                        showarrow: false,
                        font: {{ size: 11, color: '#BE123C', weight: 'bold' }},
                        bgcolor: 'rgba(255,255,255,0.85)'
                    }});
                }}

                const psiLayout = {{
                    margin: {{ l: 50, r: 20, t: 30, b: 60 }},
                    paper_bgcolor: '#FFFFFF', plot_bgcolor: '#FFFFFF',
                    height: 300,
                    xaxis: {{ tickangle: -20, tickfont: {{ size: 11, color: '#334155' }} }},
                    yaxis: {{
                        title: '<b>Inclusion Level (Ψ)</b>',
                        range: [0, 1.15],
                        tickformat: '.0%',
                        showgrid: true,
                        gridcolor: '#F1F5F9'
                    }},
                    barmode: 'group',
                    legend: {{ orientation: 'h', y: 1.15, x: 0.5, xanchor: 'center', font: {{ size: 11 }} }},
                    shapes: psiShapes,
                    annotations: psiAnnotations
                }};
                Plotly.react(psiDiv, psiTraces, psiLayout, {{ responsive: true, displayModeBar: false }});
            }}

            // 2. Junction Read Depth Decomposition Chart (IJC vs. SJC)
            if (readsDiv && window.Plotly) {{
                const sampleIds = allSamples.map(s => s.sample_id);
                const ijcValues = allSamples.map(s => s.ijc !== null && s.ijc !== undefined ? s.ijc : 0);
                const sjcValues = allSamples.map(s => s.sjc !== null && s.sjc !== undefined ? s.sjc : 0);

                const readsTraces = [
                    {{
                        x: sampleIds, y: ijcValues,
                        type: 'bar', name: 'Inclusion Reads (IJC)',
                        text: ijcValues.map(v => v > 0 ? v : ''),
                        textposition: 'inside',
                        marker: {{ color: '#2563EB' }}
                    }},
                    {{
                        x: sampleIds, y: sjcValues,
                        type: 'bar', name: 'Skipping Reads (SJC)',
                        text: sjcValues.map(v => v > 0 ? v : ''),
                        textposition: 'inside',
                        marker: {{ color: '#F59E0B' }}
                    }}
                ];

                const readsLayout = {{
                    margin: {{ l: 60, r: 20, t: 30, b: 60 }},
                    paper_bgcolor: '#FFFFFF', plot_bgcolor: '#FFFFFF',
                    height: 300,
                    xaxis: {{ tickangle: -20, tickfont: {{ size: 11, color: '#334155' }} }},
                    yaxis: {{
                        title: '<b>Junction Read Counts</b>',
                        showgrid: true,
                        gridcolor: '#F1F5F9'
                    }},
                    barmode: 'stack',
                    legend: {{ orientation: 'h', y: 1.15, x: 0.5, xanchor: 'center', font: {{ size: 11 }} }}
                }};
                Plotly.react(readsDiv, readsTraces, readsLayout, {{ responsive: true, displayModeBar: false }});
            }}

            // 3. Replicate Sample Table
            if (tbody) {{
                let tableHtml = '';
                allSamples.forEach(s => {{
                    const isCtrl = (s.group || '').toLowerCase().includes('control');
                    const grpBadge = isCtrl
                        ? '<span class="badge" style="background:#EFF6FF; color:#1D4ED8; border:1px solid #BFDBFE;">Control</span>'
                        : '<span class="badge" style="background:#FFF1F2; color:#BE123C; border:1px solid #FECDD3;">Treatment</span>';
                    const psiStr = s.psi !== null && s.psi !== undefined ? `<b>${{(s.psi * 100).toFixed(1)}}%</b> (${{s.psi.toFixed(3)}})` : 'N/A';
                    const ijcStr = s.ijc !== null && s.ijc !== undefined ? s.ijc.toLocaleString() : 'N/A';
                    const sjcStr = s.sjc !== null && s.sjc !== undefined ? s.sjc.toLocaleString() : 'N/A';
                    const totStr = s.total_reads !== null && s.total_reads !== undefined ? `<b>${{s.total_reads.toLocaleString()}}</b>` : 'N/A';

                    let diffStr = 'N/A';
                    if (s.diff_from_mean !== null && s.diff_from_mean !== undefined) {{
                        const diffVal = s.diff_from_mean;
                        const dSign = diffVal >= 0 ? '+' : '';
                        const dColor = Math.abs(diffVal) <= 0.05 ? '#16A34A' : '#D97706';
                        diffStr = `<span style="font-weight:700; color:${{dColor}};">${{dSign}}${{(diffVal * 100).toFixed(1)}}%</span>`;
                    }}

                    tableHtml += `
                        <tr>
                            <td><b>${{s.sample_id}}</b></td>
                            <td>${{grpBadge}}</td>
                            <td>${{psiStr}}</td>
                            <td><span style="color:#2563EB; font-weight:700;">${{ijcStr}}</span></td>
                            <td><span style="color:#D97706; font-weight:700;">${{sjcStr}}</span></td>
                            <td>${{totStr}}</td>
                            <td>${{diffStr}}</td>
                        </tr>
                    `;
                }});
                tbody.innerHTML = tableHtml || `<tr><td colspan="7" style="text-align:center; color:#64748B; padding:16px;">No samples recorded.</td></tr>`;
            }}
        }}

        function handleMasterGeneSelection(geneSymbol, eventIndex = 0) {{
            if (ncbiSelect && ncbiSelect.value !== geneSymbol) ncbiSelect.value = geneSymbol;
            if (sashimiGeneSelect && sashimiGeneSelect.value !== geneSymbol) sashimiGeneSelect.value = geneSymbol;
            renderNcbiGeneDetails(geneSymbol);
            filterIsoformTable(geneSymbol);
            renderSashimiPlot(geneSymbol, eventIndex);
            renderReplicateProfile(geneSymbol, eventIndex);
        }}

        function getActiveSplicingGeneSet() {{
            if (currentFilteredGenes && currentFilteredGenes.length > 0) {{
                return new Set(currentFilteredGenes
                    .filter(g => g.current_splicing_status === 'Inclusion' || g.current_splicing_status === 'Exclusion')
                    .map(g => (g.geneSymbol || '').toUpperCase())
                    .filter(Boolean));
            }}
            return new Set((rawGeneData || [])
                .filter(g => g.current_splicing_status === 'Inclusion' || g.current_splicing_status === 'Exclusion')
                .map(g => (g.geneSymbol || '').toUpperCase())
                .filter(Boolean));
        }}

        function updateIsoformDownloadButton() {{
            const dlBtn = document.getElementById('download-isoform-csv-btn');
            if (!dlBtn) return;
            const activeSet = getActiveSplicingGeneSet();
            const activeRecords = (isoformRecords || []).filter(r => activeSet.has((r.gene_symbol || '').toUpperCase()));
            dlBtn.textContent = `📥 Download Filtered Isoforms (${{activeRecords.length}}) (.csv)`;
            dlBtn.title = `Export ${{activeRecords.length}} isoform annotations for ${{activeSet.size}} active splicing target genes meeting current thresholds`;
        }}

        let isoformShowAll = false;
        function renderIsoformRow(r) {{
            const isNmd = (r.nmd_prediction || '').includes("NMD Sensitive");
            const nmdStyle = isNmd 
                ? "background:#FEF2F2; color:#EF4444; border:1px solid #EF4444;" 
                : "background:#EFF6FF; color:#2563EB; border:1px solid #3B82F6;";
            const tier = r.impairment_tier || '';
            const riskStyle = (tier.includes("LoF") || tier.includes("Sensitive"))
                ? "background:#FEF2F2; color:#DC2626; border:1px solid #EF4444; font-weight:800;" 
                : ((tier.includes("Frame-Shift") || tier.includes("Truncated") || tier.includes("Aberrant"))
                    ? "background:#FFFBEB; color:#D97706; border:1px solid #F59E0B; font-weight:800;" 
                    : "background:#EFF6FF; color:#2563EB; border:1px solid #3B82F6; font-weight:800;");
            const dpsi = (r.delta_psi !== undefined && r.delta_psi !== null) ? Number(r.delta_psi).toFixed(3) : "0.000";
            const fc = (r.log2FoldChange !== undefined && r.log2FoldChange !== null) ? Number(r.log2FoldChange).toFixed(3) : "0.000";
            const fcColor = (r.log2FoldChange || 0) > 0 ? "#DC2626" : "#2563EB";

            return `
                <tr class="isoform-data-row" data-gene="${{(r.gene_symbol || '').toUpperCase()}}" data-coords="${{r.coordinates || ''}}" data-event="${{r.event_type || ''}}" style="cursor: pointer;" title="Click to inspect Exon Structure & Replicate Profile">
                    <td><b>${{r.gene_symbol || ''}}</b></td>
                    <td><span class="badge" style="${{riskStyle}}">${{r.impairment_tier || 'N/A'}}</span></td>
                    <td><span style="font-size:12px; font-weight:600; color:#334155;">${{r.primary_dysfunction_cause || 'N/A'}}</span></td>
                    <td><span class="badge" style="background:#F1F5F9; color:#334155; font-weight:700;">${{r.event_type || 'N/A'}}</span></td>
                    <td><code>${{r.transcript_id || 'N/A'}}</code></td>
                    <td><span style="font-size:12px; color:#64748B;">${{r.coordinates || 'N/A'}}</span></td>
                    <td><b style="color:#2563EB;">${{dpsi}}</b></td>
                    <td><b style="color:${{fcColor}};">${{fc}}</b></td>
                    <td>${{r.cds_frame || 'N/A'}}</td>
                    <td><span class="badge" style="${{nmdStyle}}">${{r.nmd_prediction || 'N/A'}}</span><br><span style="font-size:11px; color:#64748B;">${{r.ptc_position || 'N/A'}}</span></td>
                    <td><b>${{r.protein_domain || 'N/A'}}</b></td>
                    <td><span style="font-size:12px; color:#475569;">${{r.localization_consequence || 'N/A'}}</span></td>
                </tr>
            `;
        }}

        function filterIsoformTable(geneSymbol) {{
            const upper = (geneSymbol || '').trim().toUpperCase();
            const filterLabel = document.getElementById('isoform-filter-gene');
            const countLabel = document.getElementById('isoform-filter-count');
            const toggleBtn = document.getElementById('isoform-toggle-view-btn');
            const tbody = document.getElementById('isoform-table-body');

            const activeSet = getActiveSplicingGeneSet();
            const activeGeneCount = activeSet.size;

            updateIsoformDownloadButton();

            if (filterLabel) {{
                if (isoformShowAll) {{
                    filterLabel.textContent = `All Active Genes (${{activeGeneCount}})`;
                }} else {{
                    filterLabel.textContent = upper || 'None Selected';
                }}
            }}

            let matching = [];
            if (isoformShowAll) {{
                matching = (isoformRecords || []).filter(r => activeSet.has((r.gene_symbol || '').toUpperCase()));
            }} else {{
                if (upper && activeSet.has(upper)) {{
                    matching = (isoformRecords || []).filter(r => (r.gene_symbol || '').toUpperCase() === upper);
                }}
            }}

            const visibleCount = matching.length;

            if (tbody) {{
                if (!matching.length) {{
                    const msg = (activeSet.size === 0)
                        ? 'No significant alternative splicing genes meet current threshold cutoffs.'
                        : ((!upper || !activeSet.has(upper))
                            ? `${{upper || 'Selected gene'}} is outside active splicing thresholds.`
                            : `No event annotations recorded for ${{upper}}.`);
                    tbody.innerHTML = `<tr><td colspan="12" style="text-align:center; color:#64748B; padding:20px; font-weight:600;">${{msg}}</td></tr>`;
                }} else {{
                    const maxDomRows = 500;
                    const rowsToRender = matching.slice(0, maxDomRows);
                    let html = rowsToRender.map(renderIsoformRow).join('');
                    if (matching.length > maxDomRows) {{
                        html += `<tr><td colspan="12" style="text-align:center; color:#64748B; padding:12px; font-weight:600; background:#F8FAFC;">(Showing first ${{maxDomRows}} of ${{matching.length}} isoform events. Use 'Download Filtered Isoforms (.csv)' to export all records.)</td></tr>`;
                    }}
                    tbody.innerHTML = html;
                }}
            }}

            if (countLabel) {{
                if (isoformShowAll) {{
                    if (activeGeneCount > 0) {{
                        countLabel.textContent = `(Showing all ${{visibleCount}} isoform event${{visibleCount > 1 ? 's' : ''}} across ${{activeGeneCount}} gene${{activeGeneCount > 1 ? 's' : ''}} meeting thresholds)`;
                    }} else {{
                        countLabel.textContent = `(0 active splicing targets meeting current thresholds)`;
                    }}
                }} else {{
                    if (upper && activeSet.has(upper)) {{
                        countLabel.textContent = visibleCount > 0 
                            ? `(${{visibleCount}} isoform event${{visibleCount > 1 ? 's' : ''}} for ${{upper}})` 
                            : `(No event annotations recorded for ${{upper}})`;
                    }} else if (upper) {{
                        countLabel.textContent = `(${{upper}} is outside active splicing thresholds)`;
                    }} else {{
                        countLabel.textContent = `(0 active targets selected)`;
                    }}
                }}
            }}

            if (toggleBtn) {{
                if (isoformShowAll) {{
                    toggleBtn.textContent = upper ? `🎯 Show Selected Gene (${{upper}}) Only` : `🎯 Show Selected Gene Only`;
                }} else {{
                    toggleBtn.textContent = `👁️ Show All Active Genes (${{activeGeneCount}})`;
                }}
            }}
        }}

        function toggleIsoformView() {{
            isoformShowAll = !isoformShowAll;
            const currentGene = ncbiSelect ? ncbiSelect.value : '';
            filterIsoformTable(currentGene);
        }}

        function downloadIsoformCSV() {{
            if (!isoformRecords || !isoformRecords.length) return;
            const activeSet = getActiveSplicingGeneSet();
            const activeRecords = isoformRecords.filter(r => activeSet.has((r.gene_symbol || '').toUpperCase()));

            if (!activeRecords.length) {{
                alert("No isoform records match the current threshold criteria. Please adjust thresholds to export isoforms.");
                return;
            }}

            const headers = ["Gene", "Coding Impact & LoF Classification", "Molecular Consequence", "Event Type", "Transcript ID", "Coordinates", "Delta PSI", "Log2FC", "CDS Frame", "PTC & NMD Status", "PTC Position", "Exon Segment", "Cellular Consequence"];
            let csvContent = headers.join(",") + "\\n";
            activeRecords.forEach(r => {{
                const row = [
                    `"${{r.gene_symbol || ''}}"`,
                    `"${{r.impairment_tier || ''}}"`,
                    `"${{r.primary_dysfunction_cause || ''}}"`,
                    `"${{r.event_type || ''}}"`,
                    `"${{r.transcript_id || ''}}"`,
                    `"${{r.coordinates || ''}}"`,
                    (r.delta_psi !== undefined ? r.delta_psi : 0).toFixed(4),
                    (r.log2FoldChange !== undefined ? r.log2FoldChange : 0).toFixed(4),
                    `"${{r.cds_frame || ''}}"`,
                    `"${{r.nmd_prediction || ''}}"`,
                    `"${{r.ptc_position || ''}}"`,
                    `"${{r.protein_domain || ''}}"`,
                    `"${{r.localization_consequence || ''}}"`
                ];
                csvContent += row.join(",") + "\\n";
            }});

            const psiCut = psiSlider ? parseFloat(psiSlider.value).toFixed(2) : '0.10';
            const fdrCut = fdrSlider ? parseFloat(fdrSlider.value).toFixed(3) : '0.050';
            const blob = new Blob([csvContent], {{ type: 'text/csv;charset=utf-8;' }});
            const link = document.createElement("a");
            link.href = URL.createObjectURL(blob);
            link.setAttribute("download", `gensplice_isoform_annotations_dPSI${{psiCut}}_FDR${{fdrCut}}.csv`);
            document.body.appendChild(link);
            link.click();
            document.body.removeChild(link);
        }}

        function updateThresholds() {{
            const psiCut = parseFloat(psiSlider.value);
            const fdrCut = parseFloat(fdrSlider.value);

            psiValLabel.textContent = psiCut.toFixed(2);
            fdrValLabel.textContent = fdrCut.toFixed(3);

            let incCount = 0, excCount = 0, nonSigCount = 0;
            currentFilteredGenes = [];

            const volcanoPoints = {{
                Inclusion: {{ x: [], y: [], text: [], customdata: [] }},
                Exclusion: {{ x: [], y: [], text: [], customdata: [] }},
                NonSig: {{ x: [], y: [], text: [], customdata: [] }}
            }};

            rawGeneData.forEach(g => {{
                const dpsi = g.delta_psi !== undefined && g.delta_psi !== null ? Number(g.delta_psi) : 0.0;
                const fdr = g.as_fdr !== undefined && g.as_fdr !== null ? Number(g.as_fdr) : 1.0;
                const logFdr = (g.log_fdr !== undefined && g.log_fdr !== null) ? Number(g.log_fdr) : ((fdr <= 0) ? 20.0 : -Math.log10(Math.max(fdr, 1e-20)));
                const isSig = (Math.abs(dpsi) >= psiCut) && (fdr <= fdrCut);

                let status = "Non-Significant";
                let statusLabel = "Non-Significant Background";

                if (isSig && dpsi > 0) {{
                    status = "Inclusion";
                    statusLabel = `Significant Inclusion Favored (ΔPSI ≥ +${{psiCut.toFixed(2)}})`;
                    incCount++;
                }} else if (isSig && dpsi < 0) {{
                    status = "Exclusion";
                    statusLabel = `Significant Exclusion Favored (ΔPSI ≤ -${{psiCut.toFixed(2)}})`;
                    excCount++;
                }} else {{
                    nonSigCount++;
                }}

                const sign = dpsi >= 0 ? '+' : '';
                const hoverText = `<b>${{g.geneSymbol || 'Unknown'}}</b> (${{g.gene_id || 'N/A'}})<br>` +
                    `Status: <b>${{statusLabel}}</b><br>` +
                    `Event: ${{g.event_type || 'N/A'}} | Coords: ${{g.coordinates || 'N/A'}}<br>` +
                    `ΔPSI: ${{sign}}${{dpsi.toFixed(3)}}<br>` +
                    `rMATS FDR: ${{fdr.toExponential(2)}} (-log₁₀ FDR: ${{logFdr.toFixed(2)}})<br>` +
                    `rMATS p-value: ${{(g.as_pvalue || fdr).toExponential(2)}}<br>` +
                    `Read Counts: Inc=${{g.inc_counts || 0}} | Exc=${{g.exc_counts || 0}}`;

                const ptKey = (status === "Inclusion") ? "Inclusion" : ((status === "Exclusion") ? "Exclusion" : "NonSig");
                volcanoPoints[ptKey].x.push(dpsi);
                volcanoPoints[ptKey].y.push(logFdr);
                volcanoPoints[ptKey].text.push(hoverText);
                volcanoPoints[ptKey].customdata.push(g.geneSymbol || "");

                const updatedGene = {{ ...g, current_splicing_status: status }};
                currentFilteredGenes.push(updatedGene);
            }});

            const totalEvents = (typeof totalSplicingCount !== 'undefined' && totalSplicingCount > 0) ? totalSplicingCount : rawGeneData.length;
            const sigCount = incCount + excCount;
            document.getElementById('kpi-total').textContent = totalEvents.toLocaleString();
            document.getElementById('kpi-sig').textContent = sigCount.toLocaleString();
            document.getElementById('kpi-inc').textContent = incCount.toLocaleString();
            document.getElementById('kpi-exc').textContent = excCount.toLocaleString();
            document.getElementById('kpi-nonsig').textContent = Math.max(0, totalEvents - sigCount).toLocaleString();

            const activeSplicingGenes = currentFilteredGenes
                .filter(g => g.current_splicing_status === "Inclusion" || g.current_splicing_status === "Exclusion")
                .map(g => (g.geneSymbol || '').toUpperCase());

            updateNcbiDropdown(activeSplicingGenes);

            const currentGene = ncbiSelect ? ncbiSelect.value : '';
            filterIsoformTable(currentGene);
            updateIsoformDownloadButton();

            const volcanoDiv = document.getElementById('plotly-as-volcano-div');
            if (volcanoDiv && window.Plotly) {{
                let maxDataX = 0.8;
                let maxDataY = 3.5;
                rawGeneData.forEach(g => {{
                    const dpsi = Math.abs(g.delta_psi || 0);
                    const fdr = g.as_fdr !== undefined && g.as_fdr !== null ? Number(g.as_fdr) : 1.0;
                    const logFdr = (g.log_fdr !== undefined && g.log_fdr !== null) ? Number(g.log_fdr) : ((fdr <= 0) ? 20.0 : -Math.log10(Math.max(fdr, 1e-20)));
                    if (isFinite(dpsi) && dpsi > maxDataX) maxDataX = dpsi;
                    if (isFinite(logFdr) && logFdr > maxDataY) maxDataY = logFdr;
                }});

                const fdr_threshold_y = -Math.log10(Math.max(fdrCut, 1e-20));
                const max_x = Math.max(Math.ceil((maxDataX + 0.1) * 100) / 100, psiCut + 0.1, 1.05);
                const max_y = Math.max(Math.ceil((maxDataY + 1.0) * 10) / 10, Math.ceil((fdr_threshold_y + 1.5) * 10) / 10, 5.0);

                const newShapes = [
                    {{ type: 'rect', x0: -max_x, x1: max_x, y0: 0, y1: fdr_threshold_y, fillcolor: 'rgba(241, 245, 249, 0.50)', line: {{ width: 0 }}, layer: 'below' }},
                    {{ type: 'rect', x0: -psiCut, x1: psiCut, y0: fdr_threshold_y, y1: max_y, fillcolor: 'rgba(241, 245, 249, 0.50)', line: {{ width: 0 }}, layer: 'below' }},
                    {{ type: 'rect', x0: psiCut, x1: max_x, y0: fdr_threshold_y, y1: max_y, fillcolor: 'rgba(37, 99, 235, 0.08)', line: {{ width: 0 }}, layer: 'below' }},
                    {{ type: 'rect', x0: -max_x, x1: -psiCut, y0: fdr_threshold_y, y1: max_y, fillcolor: 'rgba(225, 29, 72, 0.08)', line: {{ width: 0 }}, layer: 'below' }},

                    {{ type: 'line', x0: -max_x, x1: max_x, y0: fdr_threshold_y, y1: fdr_threshold_y, line: {{ color: '#6366F1', width: 2, dash: 'dash' }} }},
                    {{ type: 'line', x0: psiCut, x1: psiCut, y0: 0, y1: max_y, line: {{ color: '#2563EB', width: 2, dash: 'dash' }} }},
                    {{ type: 'line', x0: -psiCut, x1: -psiCut, y0: 0, y1: max_y, line: {{ color: '#E11D48', width: 2, dash: 'dash' }} }}
                ];

                const newAnnotations = [
                    {{
                        x: -max_x * 0.65, y: max_y * 0.95,
                        xref: 'x', yref: 'y',
                        text: '<b>Exclusion Favored</b> (ΔPSI < 0)',
                        showarrow: false,
                        font: {{ size: 12, color: '#BE123C', family: 'sans-serif' }},
                        bgcolor: 'rgba(255, 255, 255, 0.8)',
                        bordercolor: '#FECDD3',
                        borderwidth: 1,
                        borderpad: 4
                    }},
                    {{
                        x: max_x * 0.65, y: max_y * 0.95,
                        xref: 'x', yref: 'y',
                        text: '<b>Inclusion Favored</b> (ΔPSI > 0)',
                        showarrow: false,
                        font: {{ size: 12, color: '#1D4ED8', family: 'sans-serif' }},
                        bgcolor: 'rgba(255, 255, 255, 0.8)',
                        bordercolor: '#BFDBFE',
                        borderwidth: 1,
                        borderpad: 4
                    }},
                    {{
                        x: max_x * 0.96, y: fdr_threshold_y + 0.15,
                        xref: 'x', yref: 'y',
                        text: `FDR = ${{fdrCut.toFixed(3)}}`,
                        showarrow: false,
                        font: {{ size: 11, color: '#4F46E5', family: 'sans-serif' }},
                        xanchor: 'right'
                    }}
                ];

                const updatedTraces = [
                    {{
                        x: volcanoPoints.Inclusion.x, y: volcanoPoints.Inclusion.y, text: volcanoPoints.Inclusion.text,
                        customdata: volcanoPoints.Inclusion.customdata,
                        mode: 'markers', name: 'Inclusion Favored',
                        marker: {{ color: '#2563EB', size: 10, opacity: 0.9, line: {{ width: 0.8, color: '#FFFFFF' }} }},
                        hoverinfo: 'text', visible: true
                    }},
                    {{
                        x: volcanoPoints.Exclusion.x, y: volcanoPoints.Exclusion.y, text: volcanoPoints.Exclusion.text,
                        customdata: volcanoPoints.Exclusion.customdata,
                        mode: 'markers', name: 'Exclusion Favored',
                        marker: {{ color: '#E11D48', size: 10, opacity: 0.9, line: {{ width: 0.8, color: '#FFFFFF' }} }},
                        hoverinfo: 'text', visible: true
                    }},
                    {{
                        x: volcanoPoints.NonSig.x, y: volcanoPoints.NonSig.y, text: volcanoPoints.NonSig.text,
                        customdata: volcanoPoints.NonSig.customdata,
                        mode: 'markers', name: 'Non-Significant Background',
                        marker: {{ color: '#94A3B8', size: 6, opacity: 0.5, line: {{ width: 0.5, color: '#FFFFFF' }} }},
                        hoverinfo: 'text', visible: true
                    }}
                ];

                Plotly.react(volcanoDiv, updatedTraces, volcanoDiv.layout);
                Plotly.relayout(volcanoDiv, {{
                    shapes: newShapes,
                    annotations: newAnnotations,
                    'xaxis.range': [-max_x, max_x],
                    'yaxis.range': [0, max_y]
                }});
            }}

            if (isEnrichmentGenerated) {{
                generateEnrichment();
            }}
        }}

        function generateEnrichment() {{
            const psiCut = parseFloat(psiSlider.value).toFixed(2);
            const fdrCut = parseFloat(fdrSlider.value).toFixed(3);
            
            const activeGenes = currentFilteredGenes
                .filter(g => g.current_splicing_status === "Inclusion" || g.current_splicing_status === "Exclusion")
                .map(g => (g.geneSymbol || '').toUpperCase());
            const activeSet = new Set(activeGenes);

            const goPlaceholder = document.getElementById('go-placeholder');
            const keggPlaceholder = document.getElementById('kegg-placeholder');
            if (goPlaceholder) goPlaceholder.style.display = 'none';
            if (keggPlaceholder) keggPlaceholder.style.display = 'none';

            const goDiv = document.getElementById('plotly-go-div');
            const keggDiv = document.getElementById('plotly-kegg-div');
            if (goDiv) goDiv.style.display = 'block';
            if (keggDiv) keggDiv.style.display = 'block';

            if (!activeGenes.length) {{
                currentGoData = [];
                currentKeggData = [];
                if (goDiv && window.Plotly) {{
                    Plotly.react(goDiv, [], {{
                        title: "<b>No significant splicing target genes found under current thresholds (|ΔPSI| ≥ " + psiCut + ", FDR ≤ " + fdrCut + ")</b>",
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC", height: 350
                    }});
                }}
                if (keggDiv && window.Plotly) {{
                    Plotly.react(keggDiv, [], {{
                        title: "<b>No significant splicing target genes found under current thresholds (|ΔPSI| ≥ " + psiCut + ", FDR ≤ " + fdrCut + ")</b>",
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC", height: 350
                    }});
                }}
                return;
            }}

            const baseInputSet = new Set((enrichmentInputGenes || []).map(g => String(g).trim().toUpperCase()).filter(Boolean));
            const isExactInitialSet = (activeSet.size === baseInputSet.size) && Array.from(activeSet).every(g => baseInputSet.has(g));

            function logGamma(z) {{
                const g = 7;
                const p = [
                    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
                    771.32342877765313, -176.61502916214059, 12.507343278686905,
                    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
                ];
                if (z < 0.5) {{
                    return Math.log(Math.PI) - Math.log(Math.sin(Math.PI * z)) - logGamma(1 - z);
                }}
                z -= 1;
                let x = p[0];
                for (let i = 1; i < g + 2; i++) {{
                    x += p[i] / (z + i);
                }}
                const t = z + g + 0.5;
                return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
            }}

            function logChoose(nVal, kVal) {{
                if (kVal < 0 || kVal > nVal) return -Infinity;
                if (kVal === 0 || kVal === nVal) return 0;
                return logGamma(nVal + 1) - logGamma(kVal + 1) - logGamma(nVal - kVal + 1);
            }}

            function hypergeomUpperTail(kHits, popM, pathK, sampleN) {{
                if (kHits <= 0) return 1.0;
                const M = Math.max(popM, pathK, sampleN, 1);
                const K = Math.min(Math.max(pathK, kHits), M);
                const n = Math.min(Math.max(sampleN, kHits), M);
                const maxHits = Math.min(K, n);
                const denom = logChoose(M, n);
                const logs = [];
                let maxLog = -Infinity;
                for (let i = kHits; i <= maxHits; i++) {{
                    if (n - i > M - K) continue;
                    const lp = logChoose(K, i) + logChoose(M - K, n - i) - denom;
                    logs.push(lp);
                    if (lp > maxLog) maxLog = lp;
                }}
                if (!logs.length || !isFinite(maxLog)) return 1.0;
                let sumExp = 0.0;
                for (let j = 0; j < logs.length; j++) {{
                    sumExp += Math.exp(logs[j] - maxLog);
                }}
                const p = Math.exp(maxLog) * sumExp;
                if (!isFinite(p)) return 1.0;
                return Math.min(1.0, Math.max(1e-50, p));
            }}

            function parsePathwayDenominator(r, fallbackMin) {{
                if (r.pathwaySize && Number(r.pathwaySize) > 0) {{
                    return Math.max(Number(r.pathwaySize), fallbackMin);
                }}
                const ov = String(r.overlap || '');
                if (ov.includes('/')) {{
                    const denom = parseInt(ov.split('/')[1], 10);
                    if (isFinite(denom) && denom > 0) return Math.max(denom, fallbackMin);
                }}
                return Math.max(fallbackMin, 1);
            }}

            function buildProcessedEnrichment(records) {{
                if (!records || !records.length) return [];
                const nActive = activeSet.size;
                if (nActive === 0) return [];

                const matched = [];
                const bgPopM = (typeof enrichmentBgSize !== 'undefined' && enrichmentBgSize > 0) ? enrichmentBgSize : 20000;
                records.forEach(r => {{
                    const poolStr = r.candidateGenes || r.genes || '';
                    const rawGenes = Array.from(new Set(poolStr.split(';').map(g => g.trim().toUpperCase()).filter(Boolean)));
                    const matching = rawGenes.filter(g => activeSet.has(g));
                    if (matching.length > 0) {{
                        const pathK = parsePathwayDenominator(r, rawGenes.length);
                        if (isExactInitialSet) {{
                            const pNum = (r.rawPvalue !== undefined && r.rawPvalue !== null) ? Number(r.rawPvalue) : parseFloat(r.pvalue || 1.0);
                            const adjNum = (r.rawAdjPvalue !== undefined && r.rawAdjPvalue !== null) ? Number(r.rawAdjPvalue) : parseFloat(r.adjPvalue || pNum);
                            matched.push({{
                                term: r.term,
                                count: matching.length,
                                overlap: r.overlap || `${{matching.length}}/${{pathK}}`,
                                rawP: pNum,
                                rawAdj: adjNum,
                                pvalue: r.pvalue || pNum.toExponential(2),
                                adjPvalue: r.adjPvalue || adjNum.toExponential(2),
                                logP: parseFloat(r.logP || 0),
                                genes: matching.join('; ')
                            }});
                        }} else {{
                            const pNum = hypergeomUpperTail(matching.length, bgPopM, pathK, nActive);
                            const logP = Number((-Math.log10(Math.max(pNum, 1e-50))).toFixed(2));
                            matched.push({{
                                term: r.term,
                                count: matching.length,
                                overlap: `${{matching.length}}/${{pathK}}`,
                                rawP: pNum,
                                rawAdj: pNum,
                                pvalue: pNum.toExponential(2),
                                adjPvalue: pNum.toExponential(2),
                                logP: logP,
                                genes: matching.join('; ')
                            }});
                        }}
                    }}
                }});

                if (!matched.length) {{
                    return [];
                }}

                matched.sort((a, b) => a.rawP - b.rawP);

                if (!isExactInitialSet) {{
                    const m = matched.length;
                    let cummin = 1.0;
                    for (let idx = m - 1; idx >= 0; idx--) {{
                        const rank = idx + 1;
                        const adj = Math.min(cummin, (matched[idx].rawP * m) / rank);
                        cummin = adj;
                        matched[idx].rawAdj = adj;
                        matched[idx].adjPvalue = adj.toExponential(2);
                    }}
                }}

                return matched.slice(0, 10);
            }}

            const sortedGo = buildProcessedEnrichment(baseGoRecords);
            const sortedKegg = buildProcessedEnrichment(baseKeggRecords);

            currentGoData = sortedGo;
            currentKeggData = sortedKegg;

            const hasBaseGo = Array.isArray(baseGoRecords) && baseGoRecords.length > 0;
            const hasBaseKegg = Array.isArray(baseKeggRecords) && baseKeggRecords.length > 0;

            if (goDiv && window.Plotly) {{
                if (sortedGo.length) {{
                    const yVal = sortedGo.map(item => item.term.length > 55 ? item.term.slice(0,55) + '...' : item.term).reverse();
                    const xVal = sortedGo.map(item => parseFloat(item.logP)).reverse();
                    const hoverText = sortedGo.map(item => `<b>${{item.term}}</b><br>-log₁₀(p): ${{item.logP}}<br>p-value: ${{item.pvalue}} | FDR: ${{item.adjPvalue}}<br>Overlap: ${{item.overlap}}<br>Associated Genes: ${{item.genes}}`).reverse();
                    Plotly.react(goDiv, [{{
                        x: xVal,
                        y: yVal,
                        type: 'bar',
                        orientation: 'h',
                        text: xVal.map(v => v.toFixed(1)),
                        textposition: 'auto',
                        marker: {{
                            color: '#3B82F6',
                            line: {{ color: '#1E40AF', width: 1 }}
                        }},
                        hoverinfo: 'text',
                        hovertext: hoverText
                    }}], {{
                        margin: {{ l: 280, r: 30, t: 30, b: 50 }},
                        xaxis: {{ title: '<b>-log₁₀(p-value)</b>' }},
                        yaxis: {{ automargin: true }},
                        template: 'plotly_white',
                        paper_bgcolor: '#FFFFFF',
                        plot_bgcolor: '#FFFFFF',
                        height: 380
                    }});
                    Plotly.Plots.resize(goDiv);
                }} else {{
                    const emptyGoTitle = hasBaseGo
                        ? `<b>No pre-computed GO terms overlap active splicing targets under current cutoffs (|ΔPSI| ≥ ${{psiCut}}, FDR ≤ ${{fdrCut}})</b>`
                        : "<b>GO enrichment unavailable: network offline without local GMT or no enriched terms found</b>";
                    Plotly.react(goDiv, [], {{
                        title: emptyGoTitle,
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC", height: 260
                    }});
                }}
            }}

            if (keggDiv && window.Plotly) {{
                if (sortedKegg.length) {{
                    const yVal = sortedKegg.map(item => item.term.length > 55 ? item.term.slice(0,55) + '...' : item.term).reverse();
                    const xVal = sortedKegg.map(item => parseFloat(item.logP)).reverse();
                    const hoverText = sortedKegg.map(item => `<b>${{item.term}}</b><br>-log₁₀(p): ${{item.logP}}<br>p-value: ${{item.pvalue}} | FDR: ${{item.adjPvalue}}<br>Overlap: ${{item.overlap}}<br>Associated Genes: ${{item.genes}}`).reverse();
                    Plotly.react(keggDiv, [{{
                        x: xVal,
                        y: yVal,
                        type: 'bar',
                        orientation: 'h',
                        text: xVal.map(v => v.toFixed(1)),
                        textposition: 'auto',
                        marker: {{
                            color: '#8B5CF6',
                            line: {{ color: '#6D28D9', width: 1 }}
                        }},
                        hoverinfo: 'text',
                        hovertext: hoverText
                    }}], {{
                        margin: {{ l: 280, r: 30, t: 30, b: 50 }},
                        xaxis: {{ title: '<b>-log₁₀(p-value)</b>' }},
                        yaxis: {{ automargin: true }},
                        template: 'plotly_white',
                        paper_bgcolor: '#FFFFFF',
                        plot_bgcolor: '#FFFFFF',
                        height: 380
                    }});
                    Plotly.Plots.resize(keggDiv);
                }} else {{
                    const emptyKeggTitle = hasBaseKegg
                        ? `<b>No pre-computed KEGG pathways overlap active splicing targets under current cutoffs (|ΔPSI| ≥ ${{psiCut}}, FDR ≤ ${{fdrCut}})</b>`
                        : "<b>KEGG enrichment unavailable: network offline without local GMT or no enriched pathways found</b>";
                    Plotly.react(keggDiv, [], {{
                        title: emptyKeggTitle,
                        paper_bgcolor: "#FFFFFF", plot_bgcolor: "#F8FAFC", height: 260
                    }});
                }}
            }}

            let noticeText = `✔ GO & KEGG Enrichment Generated for |ΔPSI| ≥ ${{psiCut}} & FDR ≤ ${{fdrCut}} • Active Splicing Target Genes: ${{activeSet.size}}`;
            if (!sortedGo.length && !sortedKegg.length) {{
                noticeText = (hasBaseGo || hasBaseKegg)
                    ? `ℹ️ No pre-computed pathways overlap the ${{activeSet.size}} active target gene(s) at |ΔPSI| ≥ ${{psiCut}} & FDR ≤ ${{fdrCut}}.`
                    : "⚠️ Enrichment unavailable: provide a local GMT file in inputs/genesets/ or connect to Enrichr (no synthetic pathways displayed)";
            }}
            const goNot = document.getElementById('go-notice');
            const keggNot = document.getElementById('kegg-notice');
            if (goNot) goNot.textContent = noticeText;
            if (keggNot) keggNot.textContent = noticeText;
        }}

        function triggerEnrichmentWithAction() {{
            if (!generateBtn) return;
            generateBtn.innerHTML = '⚡ Generating GO & KEGG...';
            isEnrichmentGenerated = true;
            
            const goCard = document.getElementById('go-card-section');
            const keggCard = document.getElementById('kegg-card-section');
            if (goCard) {{
                goCard.classList.remove('card-updating');
                void goCard.offsetWidth;
                goCard.classList.add('card-updating');
            }}
            if (keggCard) {{
                keggCard.classList.remove('card-updating');
                void keggCard.offsetWidth;
                keggCard.classList.add('card-updating');
            }}

            setTimeout(() => {{
                generateEnrichment();
                generateBtn.innerHTML = '🚀 Generate GO / KEGG';
                if (goCard) {{
                    goCard.scrollIntoView({{ behavior: 'smooth', block: 'start' }});
                }}
            }}, 200);
        }}

        function downloadFilteredCSV() {{
            if (!currentFilteredGenes.length) return;

            const targetsOnly = currentFilteredGenes.filter(g => g.current_splicing_status === "Inclusion" || g.current_splicing_status === "Exclusion");
            const exportList = targetsOnly.length > 0 ? targetsOnly : currentFilteredGenes;

            const headers = ["geneSymbol", "gene_id", "splicing_status", "delta_psi", "as_fdr", "as_pvalue", "event_type", "coordinates", "inc_counts", "exc_counts", "log2FoldChange", "deg_fdr"];
            let csvContent = headers.join(",") + "\\n";

            exportList.forEach(g => {{
                const row = [
                    `"${{g.geneSymbol || ''}}"`,
                    `"${{g.gene_id || ''}}"`,
                    `"${{g.current_splicing_status || ''}}"`,
                    (g.delta_psi !== undefined ? Number(g.delta_psi) : 0).toFixed(4),
                    (g.as_fdr !== undefined ? Number(g.as_fdr) : 1.0).toExponential(3),
                    (g.as_pvalue !== undefined ? Number(g.as_pvalue) : 1.0).toExponential(3),
                    `"${{g.event_type || 'None'}}"`,
                    `"${{g.coordinates || 'N/A'}}"` ,
                    g.inc_counts || 0,
                    g.exc_counts || 0,
                    (g.log2FoldChange !== undefined ? Number(g.log2FoldChange) : 0).toFixed(4),
                    (g.deg_fdr !== undefined ? Number(g.deg_fdr) : 1.0).toExponential(3)
                ];
                csvContent += row.join(",") + "\\n";
            }});

            const psiCut = psiSlider.value;
            const fdrCut = fdrSlider.value;
            const blob = new Blob([csvContent], {{ type: 'text/csv;charset=utf-8;' }});
            const link = document.createElement("a");
            const url = URL.createObjectURL(blob);
            
            link.setAttribute("href", url);
            link.setAttribute("download", `gensplice_splicing_targets_dPSI${{psiCut}}_FDR${{fdrCut}}.csv`);
            document.body.appendChild(link);
            link.click();
            document.body.removeChild(link);
        }}

        function downloadGoCSV() {{
            if (!isEnrichmentGenerated || !currentGoData || !currentGoData.length) {{
                alert("Please click '🚀 Generate GO / KEGG' first to compute enrichment data before downloading.");
                return;
            }}
            let csvContent = "GO Term,Overlap,P-value,Adjusted P-value,Associated Genes\\n";
            currentGoData.forEach(r => {{
                csvContent += `"${{r.term}}","${{r.overlap}}","${{r.pvalue}}","${{r.adjPvalue}}","${{r.genes}}"\\n`;
            }});
            const blob = new Blob([csvContent], {{ type: 'text/csv;charset=utf-8;' }});
            const link = document.createElement("a");
            link.href = URL.createObjectURL(blob);
            link.setAttribute("download", `go_enrichment_splicing_targets_dPSI${{psiSlider.value}}_FDR${{fdrSlider.value}}.csv`);
            document.body.appendChild(link);
            link.click();
            document.body.removeChild(link);
        }}

        function downloadKeggCSV() {{
            if (!isEnrichmentGenerated || !currentKeggData || !currentKeggData.length) {{
                alert("Please click '🚀 Generate GO / KEGG' first to compute enrichment data before downloading.");
                return;
            }}
            let csvContent = "KEGG Pathway,Overlap,P-value,Adjusted P-value,Associated Genes\\n";
            currentKeggData.forEach(r => {{
                csvContent += `"${{r.term}}","${{r.overlap}}","${{r.pvalue}}","${{r.adjPvalue}}","${{r.genes}}"\\n`;
            }});
            const blob = new Blob([csvContent], {{ type: 'text/csv;charset=utf-8;' }});
            const link = document.createElement("a");
            link.href = URL.createObjectURL(blob);
            link.setAttribute("download", `kegg_enrichment_splicing_targets_dPSI${{psiSlider.value}}_FDR${{fdrSlider.value}}.csv`);
            document.body.appendChild(link);
            link.click();
            document.body.removeChild(link);
        }}

        psiSlider.addEventListener('input', updateThresholds);
        fdrSlider.addEventListener('input', updateThresholds);
        downloadBtn.addEventListener('click', downloadFilteredCSV);
        if (downloadGoBtn) downloadGoBtn.addEventListener('click', downloadGoCSV);
        if (downloadKeggBtn) downloadKeggBtn.addEventListener('click', downloadKeggCSV);
        if (ncbiSelect) {{
            ncbiSelect.addEventListener('change', (e) => handleMasterGeneSelection(e.target.value));
        }}
        if (sashimiGeneSelect) {{
            sashimiGeneSelect.addEventListener('change', (e) => handleMasterGeneSelection(e.target.value));
        }}
        if (sashimiEventSelect) {{
            sashimiEventSelect.addEventListener('change', (e) => {{
                const curGene = sashimiGeneSelect ? sashimiGeneSelect.value : (ncbiSelect ? ncbiSelect.value : '');
                const evIdx = parseInt(e.target.value, 10);
                if (replicateEventSelect && evIdx >= 0) replicateEventSelect.value = evIdx;
                renderSashimiPlot(curGene, evIdx);
                renderReplicateProfile(curGene, evIdx >= 0 ? evIdx : 0);
            }});
        }}
        if (replicateEventSelect) {{
            replicateEventSelect.addEventListener('change', (e) => {{
                const curGene = sashimiGeneSelect ? sashimiGeneSelect.value : (ncbiSelect ? ncbiSelect.value : '');
                const evIdx = parseInt(e.target.value, 10);
                if (sashimiEventSelect) sashimiEventSelect.value = evIdx;
                renderReplicateProfile(curGene, evIdx >= 0 ? evIdx : 0);
                renderSashimiPlot(curGene, evIdx >= 0 ? evIdx : 0);
            }});
        }}
        const volcanoDivEl = document.getElementById('plotly-as-volcano-div');
        if (volcanoDivEl) {{
            volcanoDivEl.on('plotly_click', function(data) {{
                if (data && data.points && data.points.length > 0) {{
                    const sym = data.points[0].customdata;
                    if (sym) {{
                        handleMasterGeneSelection(sym);
                    }}
                }}
            }});
        }}
        const isoformTbody = document.getElementById('isoform-table-body');
        if (isoformTbody) {{
            isoformTbody.addEventListener('click', (e) => {{
                const tr = e.target.closest('tr.isoform-data-row');
                if (tr && tr.dataset.gene) {{
                    const g = tr.dataset.gene;
                    const coords = tr.dataset.coords;
                    let targetIdx = 0;
                    const events = (sashimiEventsMap && sashimiEventsMap[g]) || [];
                    if (coords && events.length) {{
                        const found = events.findIndex(ev => ev.coordinates === coords);
                        if (found >= 0) targetIdx = found;
                    }}
                    handleMasterGeneSelection(g, targetIdx);
                }}
            }});
        }}
        if (downloadIsoformBtn) {{
            downloadIsoformBtn.addEventListener('click', downloadIsoformCSV);
        }}
        if (toggleIsoformBtn) {{
            toggleIsoformBtn.addEventListener('click', toggleIsoformView);
        }}
        if (generateBtn) {{
            generateBtn.addEventListener('click', triggerEnrichmentWithAction);
        }}

        updateThresholds();
    </script>
</body>
</html>
"""

    with open(output_html_path, "w", encoding="utf-8") as f:
        f.write(full_html)

    try:
        os.chmod(output_html_path, 0o644)
    except Exception:
        pass

    print(f"  ✔ Standalone Light Mode HTML Report updated: {output_html_path}")
    return output_html_path
