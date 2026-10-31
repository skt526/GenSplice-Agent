import re
import plotly.graph_objects as go

def resolve_gene_exon_coords(gene_symbol: str, event_type: str, coordinates: str, strand: str = None):
    """
    Parses authentic genomic exon-intron coordinates for alternative splicing events.
    Strictly validates coordinates for SE, RI, MXE, A5SS, and A3SS without fabrication.
    Extracts strand ('+' or '-') from explicit argument or trailing ':+' / ':-' suffix.
    """
    event = (event_type or "SE").upper()
    chrom = "chr1"
    resolved_strand = str(strand).strip() if strand and str(strand).strip() in ("+", "-") else None
    
    if not coordinates or coordinates == "N/A":
        return {
            "chrom": chrom,
            "strand": resolved_strand or "+",
            "event_type": event,
            "nums": [],
            "ex1": (0, 0),
            "ex2": (0, 0),
            "ex3": (0, 0),
            "valid": False,
            "reason": f"No coordinates provided for {gene_symbol} ({event})"
        }
        
    raw_coord = str(coordinates).strip()
    parts = [p.strip() for p in raw_coord.split(":") if p.strip()]
    if parts and parts[-1] in ("+", "-"):
        if not resolved_strand:
            resolved_strand = parts[-1]
        parts = parts[:-1]

    strand_final = resolved_strand or "+"

    if parts and not re.match(r'^\d+(?:\s*-\s*\d+)+$', parts[0]):
        raw_chrom = parts[0]
        if re.match(r'^(?:[0-9]+|[XYM]|MT)$', raw_chrom, re.IGNORECASE):
            chrom = f"chr{raw_chrom}"
        elif raw_chrom.lower().startswith("chr"):
            chrom = "chr" + raw_chrom[3:]
        else:
            chrom = raw_chrom
        coord_clean = ":".join(parts[1:])
    else:
        coord_clean = ":".join(parts)

    nums = [int(n) for n in re.findall(r'\d+', coord_clean)]

    if event == "MXE":
        if len(nums) < 8:
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": (0, 0), "ex2": (0, 0), "ex3": (0, 0),
                "valid": False,
                "reason": f"Incomplete MXE coordinates: found {len(nums)}/8 coordinates. MXE requires 8 coordinates (upstream, 1st exon, 2nd exon, downstream)."
            }
        ex1 = (nums[0], nums[1])
        ex2a = (nums[2], nums[3])
        ex2b = (nums[4], nums[5])
        ex3 = (nums[6], nums[7])
        if not (ex1[0] < ex1[1] and ex2a[0] < ex2a[1] and ex2b[0] < ex2b[1] and ex3[0] < ex3[1]):
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": ex1, "ex2": ex2a, "ex3": ex3,
                "valid": False,
                "reason": f"Invalid coordinate boundaries in MXE for {gene_symbol}."
            }
        return {
            "chrom": chrom,
            "strand": strand_final,
            "event_type": event,
            "nums": nums,
            "ex1": ex1,
            "ex2a": ex2a,
            "ex2b": ex2b,
            "ex3": ex3,
            "ex2": ex2b if strand_final == "-" else ex2a,
            "valid": True
        }

    elif event in ["A5SS", "A3SS"]:
        if len(nums) < 6:
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": (0, 0), "ex2": (0, 0), "ex3": (0, 0),
                "valid": False,
                "reason": f"Incomplete {event} coordinates: found {len(nums)}/6 coordinates. Flanking, long exon, and short exon coordinates required."
            }
        ex_flank = (nums[0], nums[1])
        ex_long = (nums[2], nums[3])
        ex_short = (nums[4], nums[5])
        long_len = ex_long[1] - ex_long[0]
        short_len = ex_short[1] - ex_short[0]
        if long_len <= short_len or not (ex_flank[0] < ex_flank[1] and ex_long[0] < ex_long[1] and ex_short[0] < ex_short[1]):
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": ex_flank, "ex2": ex_long, "ex3": ex_short,
                "valid": False,
                "reason": f"Inconsistent {event} coordinates: long exon ({long_len} bp) is not longer than short exon ({short_len} bp)."
            }
        
        # Calculate authentic core and extension boundaries
        if ex_long[0] == ex_short[0]:
            core = (ex_short[0], ex_short[1])
            ext = (ex_short[1], ex_long[1])
        elif ex_long[1] == ex_short[1]:
            core = (ex_short[0], ex_short[1])
            ext = (ex_long[0], ex_short[0])
        else:
            core = (ex_short[0], ex_short[1])
            ext = (min(ex_long[0], ex_short[0]), max(ex_long[1], ex_short[1]))
            
        return {
            "chrom": chrom,
            "strand": strand_final,
            "event_type": event,
            "nums": nums,
            "ex_flank": ex_flank,
            "ex_long": ex_long,
            "ex_short": ex_short,
            "ex_core": core,
            "ex_ext": ext,
            "ex1": ex_flank,
            "ex2": ex_long,
            "ex3": ex_short,
            "valid": True
        }

    elif event == "RI":
        if len(nums) < 6:
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": (0, 0), "ex2": (0, 0), "ex3": (0, 0),
                "valid": False,
                "reason": f"Incomplete RI coordinates: found {len(nums)}/6 coordinates."
            }
        ex1 = (nums[0], nums[1])
        ex2 = (nums[2], nums[3])
        ex3 = (nums[4], nums[5])
        if not (ex1[0] < ex1[1] and ex3[0] < ex3[1]):
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": ex1, "ex2": ex2, "ex3": ex3,
                "valid": False,
                "reason": f"Invalid RI coordinate boundaries for {gene_symbol}."
            }
        intron_s = min(ex1[1], ex3[0])
        intron_e = max(ex1[1], ex3[0])
        return {
            "chrom": chrom,
            "strand": strand_final,
            "event_type": event,
            "nums": nums,
            "ex1": ex1,
            "ex2": ex2,
            "ex3": ex3,
            "ri_intron": (intron_s, intron_e),
            "valid": True
        }

    else:  # SE or default
        if len(nums) < 6:
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": (0, 0), "ex2": (0, 0), "ex3": (0, 0),
                "valid": False,
                "reason": f"Incomplete SE coordinates: found {len(nums)}/6 coordinates. Upstream, cassette, and downstream exons required."
            }
        ex1 = (nums[0], nums[1])
        ex2 = (nums[2], nums[3])
        ex3 = (nums[4], nums[5])
        if not (ex1[0] < ex1[1] and ex2[0] < ex2[1] and ex3[0] < ex3[1]):
            return {
                "chrom": chrom,
                "strand": strand_final,
                "event_type": event,
                "nums": nums,
                "ex1": ex1, "ex2": ex2, "ex3": ex3,
                "valid": False,
                "reason": f"Invalid SE coordinate boundaries for {gene_symbol}."
            }
        return {
            "chrom": chrom,
            "strand": strand_final,
            "event_type": event,
            "nums": nums,
            "ex1": ex1,
            "ex2": ex2,
            "ex3": ex3,
            "valid": True
        }


def plot_exon_structure(
    gene_symbol: str = "Target",
    event_type: str = "SE",
    coordinates: str = "N/A",
    inc_counts: int = 0,
    exc_counts: int = 0,
    delta_psi: float = 0.0,
    strand: str = None
) -> go.Figure:
    """
    Renders an interactive 2D Sashimi-style genomic structure plot for alternative splicing events.
    Displays event-specific isoform structures for SE, RI, MXE, A5SS, and A3SS.
    Strictly uses authentic coordinates and real junction counts without fabrication.
    Respects minus-strand ('-') rMATS MXE definition (Inclusion = 2ndExon, Skipping = 1stExon).
    """
    fig = go.Figure()
    event = (event_type or "SE").upper()
    coord_data = resolve_gene_exon_coords(gene_symbol, event, coordinates, strand=strand)
    
    if not coord_data.get("valid", False):
        reason = coord_data.get("reason", "Genomic exon coordinates incomplete or unavailable")
        fig.add_annotation(
            text=f"<b>Genomic exon coordinates incomplete or unavailable for {gene_symbol} ({event})</b><br><span style='color:#DC2626; font-size:12px;'>{reason}</span><br><span style='color:#64748B; font-size:11px;'>Provided coordinates: {coordinates}</span>",
            xref="paper", yref="paper", x=0.5, y=0.5, showarrow=False,
            font=dict(size=13, color="#64748B")
        )
        fig.update_layout(
            template="plotly_white", paper_bgcolor="#FFFFFF", plot_bgcolor="#F8FAFC",
            xaxis=dict(showgrid=False, showticklabels=False), yaxis=dict(showgrid=False, showticklabels=False),
            height=300
        )
        return fig

    chrom = coord_data["chrom"]
    color_constitutive = "#2563EB"   # Classic Royal Blue
    color_alt = "#EF4444"            # Vibrant Coral Red
    color_retained = "#F59E0B"       # Amber / Orange
    color_mxe_b = "#9333EA"          # Purple / Violet
    color_inc_arc = "#10B981"        # Emerald Green
    color_exc_arc = "#8B5CF6"        # Violet

    def add_exon_box(x0, x1, y_center, height, color, name, hover_desc=None):
        fig.add_shape(
            type="rect",
            x0=x0, x1=x1,
            y0=y_center - height/2, y1=y_center + height/2,
            fillcolor=color, line=dict(color="#0F172A", width=1.5),
            layer="above"
        )
        tip = hover_desc or f"<b>{name}</b><br>Coords: {chrom}:{x0:,}-{x1:,} ({x1 - x0} bp)"
        fig.add_trace(go.Scatter(
            x=[(x0 + x1)/2], y=[y_center],
            mode="markers", marker=dict(size=1, color="rgba(0,0,0,0)"),
            name=name, hovertemplate=f"{tip}<extra></extra>"
        ))

    # =========================================================================
    # EVENT-SPECIFIC SASHIMI RENDERING
    # =========================================================================
    if event == "RI":
        ex1 = coord_data["ex1"]
        ex3 = coord_data["ex3"]
        intron = coord_data["ri_intron"]
        x_min = min(ex1[0], ex3[0]) - 250
        x_max = max(ex1[1], ex3[1]) + 250

        # Intron lines
        fig.add_trace(go.Scatter(
            x=[ex1[0], ex3[1]], y=[2, 2], mode="lines",
            line=dict(color="#94A3B8", width=2, dash="dash"),
            name="Intron Backbone (Inclusion)", hoverinfo="skip"
        ))
        fig.add_trace(go.Scatter(
            x=[ex1[0], ex3[1]], y=[-2, -2], mode="lines",
            line=dict(color="#94A3B8", width=2, dash="dash"),
            name="Intron Backbone (Exclusion)", hoverinfo="skip"
        ))

        # Top Track: Retained Intron
        add_exon_box(ex1[0], ex1[1], 2, 0.8, color_constitutive, "Exon 1 (Upstream)")
        add_exon_box(intron[0], intron[1], 2, 0.5, color_retained, "Retained Intron Block",
                     f"<b>Retained Intron Block</b><br>Span: {chrom}:{intron[0]:,}-{intron[1]:,} ({intron[1]-intron[0]} bp)<br>Status: Retained in mature transcript")
        add_exon_box(ex3[0], ex3[1], 2, 0.8, color_constitutive, "Exon 2 (Downstream)")

        # Retention Read coverage line on top track
        fig.add_trace(go.Scatter(
            x=[(intron[0] + intron[1]) / 2], y=[2.6],
            mode="text", text=[f"Retained Intron Reads: {inc_counts}"],
            textposition="top center",
            textfont=dict(color="#D97706", size=12, family="Arial Black"),
            name="Intron Retention Signal"
        ))

        # Bottom Track: Normally Spliced Exons
        add_exon_box(ex1[0], ex1[1], -2, 0.8, color_constitutive, "Exon 1 (Upstream)")
        add_exon_box(ex3[0], ex3[1], -2, 0.8, color_constitutive, "Exon 2 (Downstream)")

        # Spliced Intron Junction Arc
        mid_ri = (ex1[1] + ex3[0]) / 2
        fig.add_trace(go.Scatter(
            x=[ex1[1], mid_ri, ex3[0]], y=[-2.4, -3.5, -2.4],
            mode="lines+text", line=dict(color=color_exc_arc, width=3.5),
            text=["", f"Spliced Intron Reads: {exc_counts}", ""],
            textposition="bottom center",
            textfont=dict(color=color_exc_arc, size=11, family="Arial Bold"),
            name="Spliced Junction Arc"
        ))

    elif event == "MXE":
        ex1 = coord_data["ex1"]
        ex2a = coord_data["ex2a"]
        ex2b = coord_data["ex2b"]
        ex3 = coord_data["ex3"]
        is_minus = coord_data.get("strand") == "-"
        # Per rMATS MXE specification: on '+' strand Inclusion = 1stExon (ex2a), Skipping = 2ndExon (ex2b);
        # on '-' strand Inclusion = 2ndExon (ex2b, 5'-proximal), Skipping = 1stExon (ex2a, 3'-distal).
        inc_exon = ex2b if is_minus else ex2a
        exc_exon = ex2a if is_minus else ex2b
        inc_lbl = "Exon 2B (5'-Proximal, - Strand)" if is_minus else "Exon 2A (Isoform 1)"
        exc_lbl = "Exon 2A (3'-Distal, - Strand)" if is_minus else "Exon 2B (Isoform 2)"
        inc_short = "2B" if is_minus else "2A"
        exc_short = "2A" if is_minus else "2B"

        x_min = min(ex1[0], ex2a[0], ex2b[0], ex3[0]) - 250
        x_max = max(ex1[1], ex2a[1], ex2b[1], ex3[1]) + 250

        # Intron lines
        fig.add_trace(go.Scatter(x=[ex1[0], ex3[1]], y=[2, 2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron Track 1"))
        fig.add_trace(go.Scatter(x=[ex1[0], ex3[1]], y=[-2, -2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron Track 2"))

        # Top Track: Inclusion Isoform (rMATS IJC / IncLevel)
        add_exon_box(ex1[0], ex1[1], 2, 0.8, color_constitutive, "Exon 1")
        add_exon_box(inc_exon[0], inc_exon[1], 2, 0.8, color_alt, inc_lbl)
        add_exon_box(ex3[0], ex3[1], 2, 0.8, color_constitutive, "Exon 3")
        
        mid_1_inc = (ex1[1] + inc_exon[0]) / 2
        fig.add_trace(go.Scatter(
            x=[ex1[1], mid_1_inc, inc_exon[0]], y=[2.4, 3.2, 2.4],
            mode="lines+text", line=dict(color=color_inc_arc, width=3),
            text=["", f"Exon {inc_short} Reads: {inc_counts}", ""],
            textposition="top center", name=f"Junction 1 -> {inc_short}"
        ))
        mid_inc_3 = (inc_exon[1] + ex3[0]) / 2
        fig.add_trace(go.Scatter(
            x=[inc_exon[1], mid_inc_3, ex3[0]], y=[2.4, 3.2, 2.4],
            mode="lines", line=dict(color=color_inc_arc, width=3), name=f"Junction {inc_short} -> 3"
        ))

        # Bottom Track: Skipping Isoform (rMATS SJC)
        add_exon_box(ex1[0], ex1[1], -2, 0.8, color_constitutive, "Exon 1")
        add_exon_box(exc_exon[0], exc_exon[1], -2, 0.8, color_mxe_b, exc_lbl)
        add_exon_box(ex3[0], ex3[1], -2, 0.8, color_constitutive, "Exon 3")

        mid_1_exc = (ex1[1] + exc_exon[0]) / 2
        fig.add_trace(go.Scatter(
            x=[ex1[1], mid_1_exc, exc_exon[0]], y=[-2.4, -3.4, -2.4],
            mode="lines+text", line=dict(color=color_exc_arc, width=3),
            text=["", f"Exon {exc_short} Reads: {exc_counts}", ""],
            textposition="bottom center", name=f"Junction 1 -> {exc_short}"
        ))
        mid_exc_3 = (exc_exon[1] + ex3[0]) / 2
        fig.add_trace(go.Scatter(
            x=[exc_exon[1], mid_exc_3, ex3[0]], y=[-2.4, -3.4, -2.4],
            mode="lines", line=dict(color=color_exc_arc, width=3), name=f"Junction {exc_short} -> 3"
        ))

    elif event == "A5SS":
        ex_flank = coord_data["ex_flank"]
        ex_long = coord_data["ex_long"]
        core = coord_data["ex_core"]
        ext = coord_data["ex_ext"]
        x_min = min(ex_flank[0], ex_long[0]) - 250
        x_max = max(ex_flank[1], ex_long[1]) + 250

        # Intron lines
        fig.add_trace(go.Scatter(x=[min(core[0], ex_flank[0]), max(core[1], ex_flank[1])], y=[2, 2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron (Long)"))
        fig.add_trace(go.Scatter(x=[min(core[0], ex_flank[0]), max(core[1], ex_flank[1])], y=[-2, -2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron (Short)"))

        # Top Track: Long Exon (Core + Alt 5' Extension)
        add_exon_box(core[0], core[1], 2, 0.8, color_constitutive, "Core Exon")
        add_exon_box(ext[0], ext[1], 2, 0.8, color_alt, "Alt 5' Extension", f"<b>Alternative 5' Extension</b><br>Span: {chrom}:{ext[0]:,}-{ext[1]:,} ({ext[1]-ext[0]} bp)")
        add_exon_box(ex_flank[0], ex_flank[1], 2, 0.8, color_constitutive, "Flanking Exon")

        junc_long_x = max(core[1], ext[1]) if ex_flank[0] > max(core[1], ext[1]) else min(core[0], ext[0])
        junc_flank_x = ex_flank[0] if ex_flank[0] > max(core[1], ext[1]) else ex_flank[1]
        mid_long = (junc_long_x + junc_flank_x) / 2
        fig.add_trace(go.Scatter(
            x=[junc_long_x, mid_long, junc_flank_x], y=[2.4, 3.3, 2.4],
            mode="lines+text", line=dict(color=color_inc_arc, width=3),
            text=["", f"Long 5' Reads: {inc_counts}", ""],
            textposition="top center", name="Distal 5' Splice Junction"
        ))

        # Bottom Track: Short Exon (Core only)
        add_exon_box(core[0], core[1], -2, 0.8, color_constitutive, "Core Exon")
        add_exon_box(ex_flank[0], ex_flank[1], -2, 0.8, color_constitutive, "Flanking Exon")

        junc_short_x = core[1] if ex_flank[0] > core[1] else core[0]
        mid_short = (junc_short_x + junc_flank_x) / 2
        fig.add_trace(go.Scatter(
            x=[junc_short_x, mid_short, junc_flank_x], y=[-2.4, -3.4, -2.4],
            mode="lines+text", line=dict(color=color_exc_arc, width=3),
            text=["", f"Short 5' Reads: {exc_counts}", ""],
            textposition="bottom center", name="Proximal 5' Splice Junction"
        ))

    elif event == "A3SS":
        ex_flank = coord_data["ex_flank"]
        ex_long = coord_data["ex_long"]
        core = coord_data["ex_core"]
        ext = coord_data["ex_ext"]
        x_min = min(ex_flank[0], ex_long[0]) - 250
        x_max = max(ex_flank[1], ex_long[1]) + 250

        # Intron lines
        fig.add_trace(go.Scatter(x=[min(core[0], ex_flank[0]), max(core[1], ex_flank[1])], y=[2, 2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron (Long)"))
        fig.add_trace(go.Scatter(x=[min(core[0], ex_flank[0]), max(core[1], ex_flank[1])], y=[-2, -2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron (Short)"))

        # Top Track: Long Exon (Core + Alt 3' Extension)
        add_exon_box(ex_flank[0], ex_flank[1], 2, 0.8, color_constitutive, "Flanking Exon")
        add_exon_box(ext[0], ext[1], 2, 0.8, color_alt, "Alt 3' Extension", f"<b>Alternative 3' Extension</b><br>Span: {chrom}:{ext[0]:,}-{ext[1]:,} ({ext[1]-ext[0]} bp)")
        add_exon_box(core[0], core[1], 2, 0.8, color_constitutive, "Core Exon")

        junc_long_x = min(core[0], ext[0]) if min(core[0], ext[0]) > ex_flank[1] else max(core[1], ext[1])
        junc_flank_x = ex_flank[1] if min(core[0], ext[0]) > ex_flank[1] else ex_flank[0]
        mid_long = (junc_flank_x + junc_long_x) / 2
        fig.add_trace(go.Scatter(
            x=[junc_flank_x, mid_long, junc_long_x], y=[2.4, 3.3, 2.4],
            mode="lines+text", line=dict(color=color_inc_arc, width=3),
            text=["", f"Long 3' Reads: {inc_counts}", ""],
            textposition="top center", name="Proximal 3' Splice Junction"
        ))

        # Bottom Track: Short Exon (Core only)
        add_exon_box(ex_flank[0], ex_flank[1], -2, 0.8, color_constitutive, "Flanking Exon")
        add_exon_box(core[0], core[1], -2, 0.8, color_constitutive, "Core Exon")

        junc_short_x = core[0] if core[0] > ex_flank[1] else core[1]
        mid_short = (junc_flank_x + junc_short_x) / 2
        fig.add_trace(go.Scatter(
            x=[junc_flank_x, mid_short, junc_short_x], y=[-2.4, -3.4, -2.4],
            mode="lines+text", line=dict(color=color_exc_arc, width=3),
            text=["", f"Short 3' Reads: {exc_counts}", ""],
            textposition="bottom center", name="Distal 3' Splice Junction"
        ))

    else:
        # Default: SE (Skipped Exon / Cassette Exon)
        ex1 = coord_data["ex1"]
        ex2 = coord_data["ex2"]
        ex3 = coord_data["ex3"]
        x_min = ex1[0] - 250
        x_max = ex3[1] + 250

        # Intron lines
        fig.add_trace(go.Scatter(x=[ex1[0], ex3[1]], y=[2, 2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron (Inclusion Track)"))
        fig.add_trace(go.Scatter(x=[ex1[0], ex3[1]], y=[-2, -2], mode="lines", line=dict(color="#94A3B8", width=2, dash="dash"), hoverinfo="skip", name="Intron (Exclusion Track)"))

        # Top Track: Exon 1 - Exon 2 - Exon 3
        add_exon_box(ex1[0], ex1[1], 2, 0.8, color_constitutive, "Upstream Exon 1")
        add_exon_box(ex2[0], ex2[1], 2, 0.8, color_alt, "Alternative Skipped Exon 2", "<b>Alternative Skipped Exon</b><br>Cassette exon included in dominant isoform")
        add_exon_box(ex3[0], ex3[1], 2, 0.8, color_constitutive, "Downstream Exon 3")

        mid_1 = (ex1[1] + ex2[0]) / 2
        fig.add_trace(go.Scatter(
            x=[ex1[1], mid_1, ex2[0]], y=[2.4, 3.2, 2.4],
            mode="lines+text", line=dict(color=color_inc_arc, width=3),
            text=["", f"Inclusion J1: {inc_counts}", ""],
            textposition="top center", name="Inclusion Junction J1"
        ))

        mid_2 = (ex2[1] + ex3[0]) / 2
        fig.add_trace(go.Scatter(
            x=[ex2[1], mid_2, ex3[0]], y=[2.4, 3.2, 2.4],
            mode="lines", line=dict(color=color_inc_arc, width=3),
            name="Inclusion Junction J2"
        ))

        # Bottom Track: Exon 1 - Exon 3 (Skipping Exon 2)
        add_exon_box(ex1[0], ex1[1], -2, 0.8, color_constitutive, "Upstream Exon 1")
        add_exon_box(ex3[0], ex3[1], -2, 0.8, color_constitutive, "Downstream Exon 3")

        mid_exc = (ex1[1] + ex3[0]) / 2
        fig.add_trace(go.Scatter(
            x=[ex1[1], mid_exc, ex3[0]], y=[-2.4, -3.5, -2.4],
            mode="lines+text", line=dict(color=color_exc_arc, width=3),
            text=["", f"Exclusion J3 (Skipping): {exc_counts}", ""],
            textposition="bottom center", name="Exclusion Junction J3 (Skipping)"
        ))

    # Track Labels & Title layout
    if event == "MXE":
        if coord_data.get("strand") == "-":
            tick_inclusion = "Inclusion (Exon 2B, - Strand)"
            tick_exclusion = "Exclusion (Exon 2A, - Strand)"
        else:
            tick_inclusion = "Inclusion (Exon 2A)"
            tick_exclusion = "Exclusion (Exon 2B)"
    else:
        tick_inclusion = f"Inclusion Isoform ({event})"
        tick_exclusion = "Exclusion Isoform"

    fig.update_layout(
        title=None,
        xaxis=dict(
            title=f"<b>Genomic Coordinate ({chrom})</b>",
            range=[x_min, x_max], showgrid=True, gridcolor="#F1F5F9",
            tickformat=",d"
        ),
        yaxis=dict(
            automargin=True,
            showticklabels=True,
            tickvals=[2, -2],
            ticktext=[f"<b>{tick_inclusion}</b>", f"<b>{tick_exclusion}</b>"],
            range=[-4.8, 4.8], showgrid=False
        ),
        plot_bgcolor="#FFFFFF",
        paper_bgcolor="#FFFFFF",
        showlegend=True,
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1, font=dict(size=11)),
        margin=dict(l=180, r=40, t=30, b=40),
        height=380
    )

    return fig
