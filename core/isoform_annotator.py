"""
GenSplice-Agent Event-Level Isoform Annotation & Functional Impact Engine
- Reconstructs authentic spliced mRNA isoforms from GTF exon/CDS models and rMATS coordinates
- Converts 0-based half-open rMATS coordinates to 1-based inclusive genomic intervals
- Translates spliced coding sequences using reference genome FASTA (pyfaidx) with CDS phase awareness
- Identifies de novo Premature Termination Codons (PTC) and evaluates the canonical 50-55 nt EJC NMD rule
- Strictly grounded in molecular genetics: NO heuristic scoring (15/30/25/20%) or fabricated metrics.
"""

import os
import re
import polars as pl
import pandas as pd
from visualizer.exon_structure import resolve_gene_exon_coords

try:
    import pyfaidx
    HAS_PYFAIDX = True
except ImportError:
    HAS_PYFAIDX = False

_GTF_CACHE = {}
_FASTA_CACHE = {}

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
}


def parse_gtf_cds_structure(gtf_path: str) -> dict:
    """
    Parses an Ensembl/GENCODE GTF file to extract 1-based inclusive exon boundaries,
    CDS segments (with reading frame phase), and stop codons per gene/transcript.
    """
    if not gtf_path or not os.path.exists(gtf_path):
        return {}

    if gtf_path in _GTF_CACHE:
        return _GTF_CACHE[gtf_path]

    gene_map = {}
    re_gname = re.compile(r'(?:gene_name|gene_symbol)\s+"([^"]+)"')
    re_gid = re.compile(r'gene_id\s+"([^"]+)"')
    re_tid = re.compile(r'transcript_id\s+"([^"]+)"')

    try:
        with open(gtf_path, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue

                chrom, _, feature, start_s, end_s, _, strand, frame, attrs = parts
                if feature not in ("exon", "CDS", "stop_codon", "transcript"):
                    continue

                try:
                    start = int(start_s)
                    end = int(end_s)
                except ValueError:
                    continue

                m_tid = re_tid.search(attrs)
                if not m_tid:
                    continue
                tid = m_tid.group(1)

                m_gname = re_gname.search(attrs)
                m_gid = re_gid.search(attrs)
                gene_id = m_gid.group(1) if m_gid else None
                gene_name = m_gname.group(1).upper() if m_gname else (gene_id.upper() if gene_id else None)
                if not gene_name:
                    continue

                frame_int = int(frame) if frame.isdigit() else 0
                is_canonical = ("Ensembl_canonical" in attrs) or ("MANE_Select" in attrs)

                if gene_name not in gene_map:
                    gene_map[gene_name] = {
                        "gene_id": gene_id,
                        "strand": strand,
                        "chrom": chrom,
                        "transcripts": {}
                    }
                if gene_id:
                    gid_clean = gene_id.split(".")[0].upper()
                    if gid_clean not in gene_map:
                        gene_map[gid_clean] = gene_map[gene_name]

                t_dict = gene_map[gene_name]["transcripts"]
                if tid not in t_dict:
                    t_dict[tid] = {
                        "strand": strand,
                        "chrom": chrom,
                        "exons": [],
                        "cds": [],
                        "stop_codons": [],
                        "is_canonical": is_canonical
                    }
                elif is_canonical:
                    t_dict[tid]["is_canonical"] = True

                if feature == "exon":
                    t_dict[tid]["exons"].append((start, end))
                elif feature == "CDS":
                    t_dict[tid]["cds"].append((start, end, frame_int))
                elif feature == "stop_codon":
                    t_dict[tid]["stop_codons"].append((start, end))

        seen_ids = set()
        for g_data in gene_map.values():
            if id(g_data) in seen_ids:
                continue
            seen_ids.add(id(g_data))
            for t_data in g_data["transcripts"].values():
                t_data["exons"].sort(key=lambda x: x[0])
                t_data["cds"].sort(key=lambda x: x[0])
                t_data["stop_codons"].sort(key=lambda x: x[0])
                # Synthesize exons from CDS + stop_codons if a minimal GTF omitted exon features
                if not t_data["exons"] and t_data["cds"]:
                    raw_ex = [(c[0], c[1]) for c in t_data["cds"]] + list(t_data["stop_codons"])
                    t_data["exons"] = _merge_intervals(raw_ex)

        _GTF_CACHE[gtf_path] = gene_map
        return gene_map

    except Exception as e:
        print(f"  [Notice] GTF parsing warning: {e}.")
        return {}


def get_fasta_handle(fasta_path: str):
    """Retrieves or opens a cached pyfaidx Fasta object."""
    if not fasta_path or not os.path.exists(fasta_path) or not HAS_PYFAIDX:
        return None
    if fasta_path not in _FASTA_CACHE:
        try:
            _FASTA_CACHE[fasta_path] = pyfaidx.Fasta(fasta_path)
        except Exception as e:
            print(f"  [Notice] pyfaidx could not index FASTA {fasta_path}: {e}")
            _FASTA_CACHE[fasta_path] = None
    return _FASTA_CACHE.get(fasta_path)


def reverse_complement(dna_seq: str) -> str:
    """Computes reverse complement of a DNA nucleotide sequence."""
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return dna_seq.translate(comp)[::-1]


def get_genomic_sequence(fasta, chrom: str, start: int, end: int, strand: str = "+") -> str:
    """
    Extracts authentic genomic nucleotide sequence from FASTA using 1-based inclusive coordinates [start, end].
    Returns reverse complement if strand is '-'.
    """
    if not fasta or start <= 0 or start > end:
        return ""
    c = str(chrom)
    if c not in fasta:
        if c.lower().startswith("chr") and c[3:] in fasta:
            c = c[3:]
        elif c.lower() == "chrm" and "MT" in fasta:
            c = "MT"
        elif c.upper() == "MT" and "chrM" in fasta:
            c = "chrM"
        elif not c.lower().startswith("chr") and f"chr{c}" in fasta:
            c = f"chr{c}"
        else:
            return ""
    try:
        seq = fasta[c][start - 1:end].seq.upper()
        if strand == "-":
            return reverse_complement(seq)
        return seq
    except Exception:
        return ""


def translate_coding_sequence(dna_seq: str) -> tuple[str, int | None]:
    """
    Translates an in-frame coding sequence into amino acids using the standard genetic code.
    Returns: (amino_acid_sequence, stop_codon_start_nt_position or None)
    """
    aa_chars = []
    stop_nt_pos = None
    n_codons = len(dna_seq) // 3
    for i in range(n_codons):
        triplet = dna_seq[i * 3: i * 3 + 3].upper()
        aa = CODON_TABLE.get(triplet, "X")
        aa_chars.append(aa)
        if aa == "*":
            stop_nt_pos = i * 3
            break
    return "".join(aa_chars), stop_nt_pos


def _merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merges overlapping or directly contiguous 1-based inclusive genomic intervals."""
    valid = sorted([(int(s), int(e)) for s, e in intervals if s > 0 and s <= e], key=lambda x: x[0])
    if not valid:
        return []
    merged = [valid[0]]
    for s, e in valid[1:]:
        prev_s, prev_e = merged[-1]
        if s <= prev_e + 1:
            merged[-1] = (prev_s, max(prev_e, e))
        else:
            merged.append((s, e))
    return merged


def _subtract_interval(intervals: list[tuple[int, int]], rem_s: int, rem_e: int) -> list[tuple[int, int]]:
    """Subtracts 1-based inclusive [rem_s, rem_e] from a list of 1-based inclusive genomic intervals."""
    if rem_s <= 0 or rem_s > rem_e:
        return list(intervals)
    out = []
    for s, e in intervals:
        if e < rem_s or s > rem_e:
            out.append((s, e))
        else:
            if s < rem_s:
                out.append((s, rem_s - 1))
            if e > rem_e:
                out.append((rem_e + 1, e))
    return out


def _rmats_to_1based(seg_0b: tuple[int, int]) -> tuple[int, int]:
    """Converts rMATS 0-based half-open [start_0base, end_1base) interval to 1-based inclusive [start+1, end]."""
    s0, e1 = int(seg_0b[0]), int(seg_0b[1])
    if e1 <= s0 or e1 <= 0:
        return (0, 0)
    return (s0 + 1, e1)


def _cds_overlap_1based(seg_1b: tuple[int, int], cds_list: list) -> int:
    """Computes exact nucleotide overlap between a 1-based inclusive segment and 1-based GTF CDS intervals."""
    s, e = seg_1b
    if s <= 0 or s > e:
        return 0
    total = 0
    for c in cds_list:
        ov_s = max(s, c[0])
        ov_e = min(e, c[1])
        if ov_s <= ov_e:
            total += (ov_e - ov_s + 1)
    return total


def _build_competing_exon_models(
    ref_exons: list[tuple[int, int]],
    event_type: str,
    coord_info: dict,
    strand: str = "+"
) -> tuple[list[tuple[int, int]], list[tuple[int, int]], tuple[int, int]]:
    """
    Constructs 1-based inclusive genomic exon lists for (inclusion_exons, exclusion_exons, primary_alt_seg_1b)
    from reference transcript exons and authentic rMATS event coordinates.
    Respects rMATS minus-strand MXE convention (Inclusion = 2ndExon, Skipping = 1stExon).
    """
    base = _merge_intervals(ref_exons)
    if not coord_info.get("valid"):
        return base, base, (0, 0)

    if event_type == "SE":
        alt_1b = _rmats_to_1based(coord_info["ex2"])
        inc_exons = _merge_intervals(base + [alt_1b])
        exc_exons = _subtract_interval(base, alt_1b[0], alt_1b[1])
        return inc_exons, exc_exons, alt_1b

    if event_type == "RI":
        ri_1b = _rmats_to_1based(coord_info["ri_intron"])
        inc_exons = _merge_intervals(base + [ri_1b])
        exc_exons = _subtract_interval(base, ri_1b[0], ri_1b[1])
        return inc_exons, exc_exons, ri_1b

    if event_type == "MXE":
        ex2a_1b = _rmats_to_1based(coord_info["ex2a"])
        ex2b_1b = _rmats_to_1based(coord_info["ex2b"])
        if strand == "-":
            inc_target, exc_target = ex2b_1b, ex2a_1b
        else:
            inc_target, exc_target = ex2a_1b, ex2b_1b
        inc_exons = _merge_intervals(_subtract_interval(base, exc_target[0], exc_target[1]) + [inc_target])
        exc_exons = _merge_intervals(_subtract_interval(base, inc_target[0], inc_target[1]) + [exc_target])
        return inc_exons, exc_exons, inc_target

    if event_type in ("A5SS", "A3SS"):
        ext_1b = _rmats_to_1based(coord_info["ex_ext"])
        inc_exons = _merge_intervals(base + [ext_1b])
        exc_exons = _subtract_interval(base, ext_1b[0], ext_1b[1])
        return inc_exons, exc_exons, ext_1b

    return base, base, (0, 0)


def _count_flanking_junction_matches(exons_1b: list[tuple[int, int]], event_type: str, coord_info: dict) -> int:
    """
    Counts how many of the rMATS event's flanking splice boundaries match exon boundaries in a GTF transcript.
    Returns an integer in {0, 1, 2} so coding transcripts sharing the exact flanking splice junctions
    are prioritized over incompatible isoform backbones (e.g. alternative promoters/terminators).
    """
    if not coord_info.get("valid") or not exons_1b:
        return 0
    exon_starts = {s for s, _ in exons_1b}
    exon_ends = {e for _, e in exons_1b}

    if event_type in ("SE", "RI", "MXE"):
        ex1_1b = _rmats_to_1based(coord_info["ex1"])
        ex3_1b = _rmats_to_1based(coord_info["ex3"])
        m1 = 1 if ex1_1b[1] in exon_ends else 0
        m2 = 1 if ex3_1b[0] in exon_starts else 0
        return m1 + m2

    if event_type in ("A5SS", "A3SS"):
        flank_1b = _rmats_to_1based(coord_info["ex_flank"])
        core_1b = _rmats_to_1based(coord_info["ex_core"])
        if flank_1b[0] > core_1b[1]:
            m1 = 1 if flank_1b[0] in exon_starts else 0
            m2 = 1 if core_1b[0] in exon_starts else 0
        else:
            m1 = 1 if flank_1b[1] in exon_ends else 0
            m2 = 1 if core_1b[1] in exon_ends else 0
        return m1 + m2

    return 0


def _genomic_to_mrna_idx(exons_5to3: list[tuple[int, int]], strand: str, g_pos: int) -> int | None:
    """Maps a 1-based genomic coordinate onto its 0-based nucleotide offset along the spliced mRNA."""
    offset = 0
    for s, e in exons_5to3:
        if s <= g_pos <= e:
            return offset + ((g_pos - s) if strand == "+" else (e - g_pos))
        offset += (e - s + 1)
    return None


def _mrna_idx_to_genomic(exons_5to3: list[tuple[int, int]], strand: str, m_idx: int) -> int | None:
    """Maps a 0-based nucleotide offset along the spliced mRNA back to its 1-based genomic coordinate."""
    offset = 0
    for s, e in exons_5to3:
        length = e - s + 1
        if offset <= m_idx < offset + length:
            rel = m_idx - offset
            return (s + rel) if strand == "+" else (e - rel)
        offset += length
    return None


def _translate_isoform_exons(
    fasta,
    chrom: str,
    strand: str,
    exons_1b: list[tuple[int, int]],
    atg_genomic_pos: int
) -> dict:
    """
    Splices exon sequences 5'->3', locates the canonical start codon, translates the open reading frame,
    and calculates exact mRNA coordinates of any termination codon and the terminal exon-exon junction.
    """
    exons_5to3 = sorted(exons_1b, key=lambda x: x[0], reverse=(strand == "-"))
    exon_seqs = [get_genomic_sequence(fasta, chrom, s, e, strand=strand) for s, e in exons_5to3]
    if any(len(sq) != (e - s + 1) for sq, (s, e) in zip(exon_seqs, exons_5to3)):
        return {"valid_seq": False}

    mrna_seq = "".join(exon_seqs)
    exon_lens = [len(sq) for sq in exon_seqs]
    last_ejc_mrna_nt = sum(exon_lens[:-1]) if len(exon_lens) >= 2 else 0

    start_m = _genomic_to_mrna_idx(exons_5to3, strand, atg_genomic_pos)
    if start_m is None:
        return {
            "valid_seq": True,
            "start_lost": True,
            "num_exons": len(exon_lens),
            "last_ejc_mrna_nt": last_ejc_mrna_nt,
            "mrna_len": len(mrna_seq)
        }

    aa_seq, stop_rel_nt = translate_coding_sequence(mrna_seq[start_m:])
    stop_mrna_nt = (start_m + stop_rel_nt) if stop_rel_nt is not None else None
    stop_end_mrna_nt = (stop_mrna_nt + 3) if stop_mrna_nt is not None else None
    stop_genomic = _mrna_idx_to_genomic(exons_5to3, strand, stop_mrna_nt) if stop_mrna_nt is not None else None

    return {
        "valid_seq": True,
        "start_lost": False,
        "aa_seq": aa_seq,
        "orf_nt_len": stop_rel_nt if stop_rel_nt is not None else (len(mrna_seq) - start_m),
        "stop_rel_nt": stop_rel_nt,
        "stop_mrna_nt": stop_mrna_nt,
        "stop_end_mrna_nt": stop_end_mrna_nt,
        "stop_genomic": stop_genomic,
        "last_ejc_mrna_nt": last_ejc_mrna_nt,
        "num_exons": len(exon_lens),
        "mrna_len": len(mrna_seq)
    }


def _exonic_dist_to_last_junc_gtf(
    exons_1b: list[tuple[int, int]],
    strand: str,
    event_seg_1b: tuple[int, int]
) -> int | None:
    """Computes spliced exonic distance (bp) from the 3' end of event_seg_1b to the terminal exon-exon junction."""
    exons_5to3 = sorted(exons_1b, key=lambda x: x[0], reverse=(strand == "-"))
    if len(exons_5to3) < 2 or event_seg_1b[0] <= 0:
        return None
    last_ejc_nt = sum((e - s + 1) for s, e in exons_5to3[:-1])
    ev_3prime_genomic = event_seg_1b[1] if strand == "+" else event_seg_1b[0]
    offset = 0
    ev_mrna_pos = None
    for s, e in exons_5to3:
        if s <= ev_3prime_genomic <= e:
            ev_mrna_pos = offset + ((ev_3prime_genomic - s) if strand == "+" else (e - ev_3prime_genomic))
            break
        # If event was spliced out of exons_5to3, locate the splice junction where it resided
        if strand == "+" and ev_3prime_genomic < s:
            ev_mrna_pos = offset
            break
        if strand == "-" and ev_3prime_genomic > e:
            ev_mrna_pos = offset
            break
        offset += (e - s + 1)
    if ev_mrna_pos is None:
        ev_mrna_pos = offset
    return last_ejc_nt - ev_mrna_pos


def annotate_isoform_events(
    df_merged,
    gtf_path: str = None,
    fasta_path: str = None
) -> pd.DataFrame:
    """
    Annotates event-level alternative splicing alterations using genuine Ensembl/GENCODE GTF CDS
    and reference genome FASTA sequences. Reconstructs spliced mRNA isoforms to evaluate de novo PTC
    formation and tests the canonical 50-55 nt EJC NMD rule against terminal exon-exon junctions.
    """
    if df_merged is None or (isinstance(df_merged, pl.DataFrame) and df_merged.height == 0):
        return pd.DataFrame()

    df_pd = df_merged.to_pandas() if isinstance(df_merged, pl.DataFrame) else df_merged.copy()
    if df_pd.empty:
        return pd.DataFrame()

    gtf_annotations = parse_gtf_cds_structure(gtf_path) if gtf_path else {}
    fasta = get_fasta_handle(fasta_path) if fasta_path else None

    annotated_rows = []

    for _, row in df_pd.iterrows():
        gene = str(row.get("geneSymbol", "N/A")).upper().strip()
        gene_id = str(row.get("gene_id", "N/A")).strip()
        event_type = str(row.get("event_type", "SE")).upper().strip()
        coords = str(row.get("coordinates", "N/A"))
        dpsi = float(row.get("delta_psi", 0.0) if row.get("delta_psi") is not None else 0.0)
        log2fc = float(row.get("log2FoldChange", 0.0) if row.get("log2FoldChange") is not None else 0.0)
        inc_counts = int(row.get("inc_counts", 0) if row.get("inc_counts") is not None else 0)
        exc_counts = int(row.get("exc_counts", 0) if row.get("exc_counts") is not None else 0)

        raw_strand = row.get("strand")
        row_strand = str(raw_strand).strip() if raw_strand is not None and str(raw_strand).strip() in ("+", "-") else None
        coord_info = resolve_gene_exon_coords(gene, event_type, coords, strand=row_strand)
        gid_lookup = gene_id.split(".")[0].upper()
        g_model = gtf_annotations.get(gene) or gtf_annotations.get(gid_lookup)

        tx_id = f"Canonical Transcript ({gene})"
        domain = "Coding Exon Segment"

        if g_model and g_model.get("transcripts"):
            transcripts = g_model["transcripts"]

            def _score_tx(t_item):
                _, tdata = t_item
                tot_cds = sum((c[1] - c[0] + 1) for c in tdata.get("cds", []))
                has_cds = 1 if tot_cds > 0 else 0
                flank_matches = _count_flanking_junction_matches(tdata.get("exons", []), event_type, coord_info)
                is_canon = 1 if tdata.get("is_canonical") else 0
                return (has_cds, flank_matches, is_canon, tot_cds)

            best_tid, tx_data = max(transcripts.items(), key=_score_tx)
            tx_id = best_tid
            strand = row_strand or tx_data.get("strand") or coord_info.get("strand") or "+"
            chrom = tx_data.get("chrom") or coord_info.get("chrom", "chr1")

            cds_list = tx_data.get("cds", [])
            exons_list = tx_data.get("exons", [])
            cds_5to3 = sorted(cds_list, key=lambda x: x[0], reverse=(strand == "-"))
            tot_cds_nt = sum((c[1] - c[0] + 1) for c in cds_5to3)

            inc_exons, exc_exons, alt_seg_1b = _build_competing_exon_models(exons_list, event_type, coord_info, strand=strand)
            favored_exons = inc_exons if dpsi >= 0 else exc_exons
            opposite_exons = exc_exons if dpsi >= 0 else inc_exons

            # Check whether the event touches or spans the coding region (including retained introns & novel exons inside CDS span)
            cds_overlap_bp = _cds_overlap_1based(alt_seg_1b, cds_list)
            if event_type == "MXE" and coord_info.get("valid"):
                ov_2a = _cds_overlap_1based(_rmats_to_1based(coord_info["ex2a"]), cds_list)
                ov_2b = _cds_overlap_1based(_rmats_to_1based(coord_info["ex2b"]), cds_list)
                cds_overlap_bp = max(ov_2a, ov_2b)

            in_cds_span = False
            cds_min_g, cds_max_g = 0, 0
            if cds_list:
                cds_min_g = min(c[0] for c in cds_list)
                cds_max_g = max(c[1] for c in cds_list)
                if event_type == "MXE" and coord_info.get("valid"):
                    ex2a_1b = _rmats_to_1based(coord_info["ex2a"])
                    ex2b_1b = _rmats_to_1based(coord_info["ex2b"])
                    if (ex2a_1b[0] > 0 and ex2a_1b[1] >= cds_min_g and ex2a_1b[0] <= cds_max_g) or (
                        ex2b_1b[0] > 0 and ex2b_1b[1] >= cds_min_g and ex2b_1b[0] <= cds_max_g
                    ):
                        in_cds_span = True
                elif alt_seg_1b[0] > 0 and alt_seg_1b[1] >= cds_min_g and alt_seg_1b[0] <= cds_max_g:
                    in_cds_span = True

            # -------------------------------------------------------------
            # 1. Authentic Spliced mRNA Reconstruction & FASTA Translation
            # -------------------------------------------------------------
            translated_ok = False
            if fasta and tot_cds_nt > 0 and (cds_overlap_bp > 0 or in_cds_span) and coord_info.get("valid"):
                first_cds = cds_5to3[0]
                phase = first_cds[2] if len(first_cds) > 2 else 0
                atg_genomic = (first_cds[0] + phase) if strand == "+" else (first_cds[1] - phase)

                canon_res = _translate_isoform_exons(fasta, chrom, strand, _merge_intervals(exons_list), atg_genomic)
                fav_res = _translate_isoform_exons(fasta, chrom, strand, favored_exons, atg_genomic)

                if canon_res.get("valid_seq") and not canon_res.get("start_lost") and fav_res.get("valid_seq"):
                    translated_ok = True
                    domain = f"Coding Exon Segment ({gene})"

                    # Case A: Treatment favors the exact canonical intact ORF (e.g. dPSI > 0 restores canonical inclusion)
                    if favored_exons == _merge_intervals(exons_list) and opposite_exons != favored_exons:
                        opp_res = _translate_isoform_exons(fasta, chrom, strand, opposite_exons, atg_genomic)
                        seg_bp = alt_seg_1b[1] - alt_seg_1b[0] + 1 if alt_seg_1b[0] > 0 else 0
                        if opp_res.get("valid_seq") and (opp_res.get("start_lost") or opp_res.get("stop_genomic") != canon_res.get("stop_genomic")):
                            cds_frame = f"Canonical ORF Restored (+{seg_bp} nt productive inclusion)"
                            ptc_pos = "No PTC in Treatment-Favored Canonical Isoform"
                            nmd = "Escapes NMD (Productive Canonical Isoform Favored)"
                            tier = "🔵 Canonical ORF Preserved"
                            cause = "Productive Splicing Restoration (Suppresses Unproductive Isoform)"
                            loc = "Full-Length Canonical Protein Restored"
                        else:
                            delta_nt = canon_res["orf_nt_len"] - opp_res.get("orf_nt_len", canon_res["orf_nt_len"])
                            delta_aa = delta_nt // 3
                            cds_frame = f"In-Frame (Δ{delta_nt:+d} nt CDS, {delta_aa:+d} aa)"
                            ptc_pos = "No De Novo PTC (In-Frame Canonical Isoform)"
                            nmd = "Escapes NMD (In-Frame Alteration)"
                            tier = "🔵 In-Frame Shift"
                            cause = f"In-Frame Protein Conformation Shift ({delta_aa:+d} aa)"
                            loc = "Preserved Protein Stability with Canonical Domain Inclusion"

                    # Case B: Canonical ATG start codon deleted/excised by favored splicing event
                    elif fav_res.get("start_lost"):
                        cds_frame = "Start Codon Disrupted (Canonical ATG Excised)"
                        ptc_pos = "Canonical Translation Initiation Site Lost"
                        nmd = "Translation Initiation Disrupted"
                        tier = "🔴 LoF / Start Codon Lost"
                        cause = "Loss of Canonical Start Codon (ATG)"
                        loc = "Ablated Canonical Translation Initiation / N-Terminal Truncation"

                    # Case C: Favored isoform terminates at the exact canonical stop codon (In-Frame)
                    elif fav_res["stop_rel_nt"] is not None and fav_res["stop_genomic"] == canon_res["stop_genomic"]:
                        delta_nt = fav_res["orf_nt_len"] - canon_res["orf_nt_len"]
                        delta_aa = delta_nt // 3
                        cds_frame = f"In-Frame (Δ{delta_nt:+d} nt CDS, {delta_aa:+d} aa)"
                        ptc_pos = "No De Novo PTC (Canonical Stop Preserved)"
                        nmd = "Escapes NMD (In-Frame Alteration)"
                        tier = "🔵 In-Frame Shift"
                        cause = f"In-Frame Protein Conformation Shift ({delta_aa:+d} aa)"
                        loc = "Preserved Protein Stability with Altered Conformation"

                    # Case D: Favored isoform introduces a non-canonical termination codon (PTC or Stop-Loss)
                    elif fav_res["stop_rel_nt"] is not None:
                        c_stop_g = canon_res["stop_genomic"]
                        f_stop_g = fav_res["stop_genomic"]
                        is_upstream_ptc = (
                            True if c_stop_g is None else (
                                (f_stop_g < c_stop_g) if strand == "+" else (f_stop_g > c_stop_g)
                            )
                        )
                        ptc_codon = (fav_res["stop_rel_nt"] // 3) + 1
                        dist_to_last_junc = fav_res["last_ejc_mrna_nt"] - fav_res["stop_end_mrna_nt"]
                        mrna_delta = fav_res["mrna_len"] - canon_res["mrna_len"]

                        if is_upstream_ptc:
                            if fav_res["num_exons"] >= 2 and dist_to_last_junc > 50:
                                nmd = "NMD Sensitive (>50 nt rule)"
                                ptc_pos = f"De novo PTC at codon {ptc_codon} ({dist_to_last_junc} nt upstream of terminal EJC)"
                                tier = "🔴 LoF / NMD Sensitive"
                                if log2fc > 0.5:
                                    cause = "NMD Degradation Paradox: PTC Triggering NMD Decay despite mRNA Upregulation"
                                else:
                                    cause = "Premature Termination Codon (PTC) Triggering NMD Decay"
                                loc = "Transcript Targeted for Rapid mRNA Decay (Loss-of-Function)"
                            else:
                                nmd = "Escapes NMD (Terminal exon / <=50 nt)"
                                ejc_note = f"{dist_to_last_junc} nt to terminal EJC" if dist_to_last_junc > 0 else "within terminal exon"
                                ptc_pos = f"PTC at codon {ptc_codon} ({ejc_note}; NMD escape)"
                                tier = "🟠 Truncated Protein (NMD Escape)"
                                cause = "Truncated Protein Product (Stable NMD Escape)"
                                loc = "Truncated C-Terminal Protein Variant"

                            cds_frame = (
                                f"Frame-Shift (Δ{mrna_delta:+d} nt, early stop at codon {ptc_codon})"
                                if mrna_delta % 3 != 0
                                else f"In-Frame PTC (Δ{mrna_delta:+d} nt, stop at codon {ptc_codon})"
                            )
                        else:
                            canon_cds_3prime = (
                                max(c[1] for c in cds_list) if strand == "+" else min(c[0] for c in cds_list)
                            )
                            if f_stop_g is not None and abs(f_stop_g - canon_cds_3prime) <= 3:
                                # Poison exon skipped / excised: restores full-length canonical 3' stop site
                                nmd = "Escapes NMD (Productive Canonical Isoform Restored)"
                                ptc_pos = "No PTC in Treatment-Favored Isoform (Poison Exon Excised)"
                                tier = "🔵 Canonical ORF Preserved"
                                cds_frame = f"Canonical ORF Restored (Δ{mrna_delta:+d} nt, full-length stop at codon {ptc_codon})"
                                cause = "Productive Splicing Restoration (Excises Poison Exon / PTC)"
                                loc = "Full-Length Canonical Protein Restored"
                            else:
                                # Stop-loss / 3'UTR read-through termination downstream of canonical stop
                                if fav_res["num_exons"] >= 2 and dist_to_last_junc > 50:
                                    nmd = "NMD Sensitive (3'UTR EJC >50 nt rule)"
                                    tier = "🔴 LoF / NMD Sensitive"
                                else:
                                    nmd = "Escapes NMD (Stop-Loss C-Terminal Extension)"
                                    tier = "🟠 Aberrant Frame"
                                ptc_pos = f"Downstream stop at codon {ptc_codon} (3'UTR read-through)"
                                cds_frame = f"Frame-Shift (Δ{mrna_delta:+d} nt, C-terminal read-through)"
                                cause = "Stop-Loss Reading Frame Extension"
                                loc = "Aberrant C-Terminal Extension Sequence"

                    # Case E: No in-frame termination codon encountered before 3' transcript end
                    else:
                        mrna_delta = fav_res["mrna_len"] - canon_res["mrna_len"]
                        cds_frame = f"Frame-Shift (Δ{mrna_delta:+d} nt, Stop Codon Read-Through)"
                        ptc_pos = "Frameshift Extension / Stop Codon Read-Through"
                        nmd = "Escapes EJC-NMD (Non-Stop Read-Through)"
                        tier = "🟠 Aberrant Frame"
                        cause = "Altered C-Terminal Reading Frame Extension"
                        loc = "Aberrant C-Terminal Domain Sequence"

            # -------------------------------------------------------------
            # 2. GTF CDS Coordinate Model (when reference FASTA is absent)
            # -------------------------------------------------------------
            if not translated_ok:
                if cds_overlap_bp > 0 or in_cds_span:
                    domain = f"Coding Exon Segment ({gene})"
                    if event_type == "MXE" and coord_info.get("valid"):
                        ex2a_1b = _rmats_to_1based(coord_info["ex2a"])
                        ex2b_1b = _rmats_to_1based(coord_info["ex2b"])
                        inc_seg = ex2b_1b if strand == "-" else ex2a_1b
                        exc_seg = ex2a_1b if strand == "-" else ex2b_1b

                        def _eff_seg_len(seg_1b):
                            ov = _cds_overlap_1based(seg_1b, cds_list)
                            if ov > 0:
                                return ov
                            if seg_1b[0] > 0 and cds_list and seg_1b[0] >= cds_min_g and seg_1b[1] <= cds_max_g:
                                return seg_1b[1] - seg_1b[0] + 1
                            return 0

                        ov_inc = _eff_seg_len(inc_seg)
                        ov_exc = _eff_seg_len(exc_seg)
                        eff_delta_nt = (ov_inc - ov_exc) if dpsi >= 0 else (ov_exc - ov_inc)
                        fav_event_seg = inc_seg if dpsi >= 0 else exc_seg
                    elif event_type == "RI" and in_cds_span and alt_seg_1b[0] > 0:
                        eff_delta_nt = alt_seg_1b[1] - alt_seg_1b[0] + 1
                        fav_event_seg = alt_seg_1b
                    else:
                        sign = 1 if dpsi >= 0 else -1
                        seg_coding_bp = cds_overlap_bp if cds_overlap_bp > 0 else (
                            (alt_seg_1b[1] - alt_seg_1b[0] + 1) if (in_cds_span and alt_seg_1b[0] > 0) else 0
                        )
                        eff_delta_nt = sign * seg_coding_bp
                        fav_event_seg = alt_seg_1b

                    if abs(eff_delta_nt) % 3 == 0 and event_type != "RI":
                        delta_aa = eff_delta_nt // 3
                        cds_frame = f"In-Frame (Δ{eff_delta_nt:+d} nt CDS, {delta_aa:+d} aa)"
                        ptc_pos = "No De Novo PTC (In-Frame; FASTA required for internal codon check)"
                        nmd = "Escapes NMD (In-Frame Alteration)"
                        tier = "🔵 In-Frame Shift"
                        cause = f"In-Frame Coding Variation ({delta_aa:+d} aa)"
                        loc = "Altered Protein Conformation / Binding Interface"
                    else:
                        shift_nt = abs(eff_delta_nt) % 3
                        cds_frame = (
                            f"Frame-Shift (Δ{eff_delta_nt:+d} nt CDS, +{shift_nt} nt shift)"
                            if shift_nt != 0
                            else f"Retained Coding Intron ({abs(eff_delta_nt)} nt; putative in-intron PTC)"
                        )
                        dist_ejc = _exonic_dist_to_last_junc_gtf(favored_exons, strand, fav_event_seg)
                        if dist_ejc is not None:
                            if dist_ejc > 50:
                                nmd = "NMD Sensitive (>50 nt rule)"
                                ptc_pos = f"Putative PTC region >50 nt upstream of terminal EJC ({dist_ejc} exonic nt)"
                                tier = "🔴 LoF / NMD Sensitive"
                                cause = "Frameshift Loss of Function (Putative NMD Target)"
                                loc = "Transcript Targeted for Rapid mRNA Decay"
                            else:
                                nmd = "Escapes NMD (Terminal exon / <=50 nt)"
                                ptc_pos = "Alteration within <=50 nt of terminal EJC or in last exon (NMD escape)"
                                tier = "🟠 Truncated Protein (NMD Escape)"
                                cause = "Frameshift Protein Truncation (NMD Escape)"
                                loc = "Truncated C-terminal Product / Partial Loss"
                        else:
                            nmd = "NMD Candidate (Putative frameshift)"
                            ptc_pos = "Downstream PTC in altered reading frame"
                            tier = "🔴 LoF / NMD Sensitive"
                            cause = "Frameshift Reading Alteration"
                            loc = "Aberrant Reading Frame"
                else:
                    cds_frame = "Non-Coding / UTR Exon Event"
                    ptc_pos = "N/A (Untranslated Region)"
                    nmd = "NMD Inactive (Non-coding/UTR)"
                    tier = "⚪ Non-Coding / UTR"
                    cause = "Untranslated Region (UTR) Splicing Variation"
                    loc = "Preserved Coding Sequence (Regulatory / UTR Variation)"
                    domain = "Untranslated Region (UTR)"

        else:
            # Coordinate-only calculation when neither GTF nor FASTA is provided
            nums = coord_info.get("nums", [])
            if event_type == "MXE" and len(nums) >= 6:
                len_2a = abs(nums[3] - nums[2])
                len_2b = abs(nums[5] - nums[4])
                exon_len = abs(len_2a - len_2b)
            elif event_type in ("A5SS", "A3SS") and coord_info.get("valid"):
                ext = coord_info["ex_ext"]
                exon_len = abs(ext[1] - ext[0])
            elif event_type == "RI" and coord_info.get("valid"):
                ri = coord_info["ri_intron"]
                exon_len = abs(ri[1] - ri[0])
            elif len(nums) >= 4:
                exon_len = abs(nums[3] - nums[2])
            elif len(nums) >= 2:
                exon_len = abs(nums[1] - nums[0])
            else:
                exon_len = 0

            tx_id = f"Event_{gene}_{event_type}"
            domain = "Exon Segment"
            if not coord_info.get("valid") and exon_len == 0:
                cds_frame = "Coordinates Incomplete (Frame Undetermined)"
                ptc_pos = "Unavailable (Incomplete exon coordinates)"
                nmd = "Undetermined (Incomplete coordinates)"
                tier = "⚪ Undetermined"
                cause = "Incomplete Event Coordinates"
                loc = "Requires Complete Genomic Coordinates & Reference GTF/FASTA"
            elif exon_len % 3 == 0:
                cds_frame = f"In-Frame Event ({exon_len} bp, {exon_len // 3} aa)"
                ptc_pos = "In-Frame (Requires GTF/FASTA for codon translation)"
                nmd = "Escapes NMD (In-Frame)"
                tier = "🔵 In-Frame"
                cause = "In-Frame Isoform Variation"
                loc = "Protein Structural Variation"
            else:
                cds_frame = f"Frame-Shift ({exon_len} bp, +{exon_len % 3} nt)"
                ptc_pos = f"Altered Reading Frame (+{exon_len % 3} nt)"
                nmd = "NMD Candidate (Frameshift)"
                tier = "🟠 Frame-Shift"
                cause = "Frameshift Isoform Variation"
                loc = "Potential Reading Frame Alteration"

        splicing_status = row.get("splicing_status", "Non-Significant")
        annotated_rows.append({
            "geneSymbol": gene,
            "gene_id": gene_id,
            "splicing_status": splicing_status,
            "event_type": event_type,
            "transcript_id": tx_id,
            "coordinates": coords,
            "delta_psi": dpsi,
            "log2FoldChange": log2fc,
            "inc_counts": inc_counts,
            "exc_counts": exc_counts,
            "impairment_tier": tier,
            "primary_dysfunction_cause": cause,
            "cds_frame": cds_frame,
            "ptc_position": ptc_pos,
            "nmd_prediction": nmd,
            "protein_domain": domain,
            "localization_consequence": loc
        })

    return pd.DataFrame(annotated_rows)
