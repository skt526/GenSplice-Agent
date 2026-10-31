import json
import os
import re
import subprocess
import tempfile
import unittest
from pathlib import Path

import pandas as pd
import polars as pl

from core.deg_calculator import run_deg_analysis
from core.deg_loader import load_deg_data, parse_gtf_gene_map
from core.enrichment import fetch_enrichment
from core.fastp_parser import get_mean_read_length_from_fastp
from core.fastq_detector import detect_fastq_samples_in_dir
from core.isoform_annotator import annotate_isoform_events
from core.merger import merge_deg_and_rmats
from core.rmats_loader import load_rmats_data
from visualizer.exon_structure import plot_exon_structure, resolve_gene_exon_coords
from visualizer.report_exporter import _parse_replicate_values, export_html_report


def _revcomp(seq: str) -> str:
    table = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(table)[::-1]


class TestGenSpliceIntegrity(unittest.TestCase):
    def test_exon_structure_coordinate_parsing(self):
        # 1. Ensembl bare integer chromosome must not leak '1' into exon coordinates
        res_ens = resolve_gene_exon_coords("BRCA1", "SE", "1:100-200:300-400:500-600:+")
        self.assertTrue(res_ens["valid"])
        self.assertEqual(res_ens["chrom"], "chr1")
        self.assertEqual(res_ens["nums"], [100, 200, 300, 400, 500, 600])
        self.assertEqual(res_ens["ex1"], (100, 200))
        self.assertEqual(res_ens["ex2"], (300, 400))
        self.assertEqual(res_ens["ex3"], (500, 600))

        # 2. Mitochondrial MT chromosome
        res_mt = resolve_gene_exon_coords("MT-ND1", "SE", "MT:10-20:30-40:50-60:-")
        self.assertTrue(res_mt["valid"])
        self.assertEqual(res_mt["chrom"], "chrMT")
        self.assertEqual(res_mt["nums"], [10, 20, 30, 40, 50, 60])

        # 3. Unplaced scaffolds with embedded digits must not leak scaffold digits
        res_scaf = resolve_gene_exon_coords(
            "LOC1", "SE", "KI270728.1:1000-1100:1500-1600:2000-2100:+"
        )
        self.assertTrue(res_scaf["valid"])
        self.assertEqual(res_scaf["chrom"], "KI270728.1")
        self.assertEqual(res_scaf["nums"], [1000, 1100, 1500, 1600, 2000, 2100])

        res_gl = resolve_gene_exon_coords(
            "LOC2", "SE", "chrUn_GL000219v1:100-200:300-400:500-600:+"
        )
        self.assertTrue(res_gl["valid"])
        self.assertEqual(res_gl["chrom"], "chrUn_GL000219v1")
        self.assertEqual(res_gl["nums"], [100, 200, 300, 400, 500, 600])

        # 4. Incomplete MXE (< 8 coords) and inconsistent A5SS fail honestly without fake coordinates
        res_bad_mxe = resolve_gene_exon_coords("BADMXE", "MXE", "chr2:100-200:300-400:500-600:+")
        self.assertFalse(res_bad_mxe["valid"])
        self.assertIn("MXE requires 8", res_bad_mxe["reason"])

        res_bad_a5 = resolve_gene_exon_coords("BADA5", "A5SS", "chr2:500-600:100-200:100-250:+")
        self.assertFalse(res_bad_a5["valid"])
        self.assertIn("not longer than short exon", res_bad_a5["reason"])

    def test_rmats_loader_schema_overrides_and_sex_chromosomes(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            se_path = os.path.join(tmpdir, "SE.MATS.JC.txt")
            rows = [
                "ID\tGeneID\tgeneSymbol\tchr\tstrand\texonStart_0base\texonEnd\tupstreamES\tupstreamEE\tdownstreamES\tdownstreamEE\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tPValue\tFDR\tIncLevel1\tIncLevel2\tIncLevelDifference",
                # Add rows with numeric chr '1' first, then 'X' and 'MT', and 'NA' in IncLevel1
                "1\tENSG000001\tGENE1\t1\t+\t300\t400\t100\t200\t500\t600\t20,18\t5,4\t4,3\t22,19\t0.0001\t0.001\t0.80,0.82\t0.15,0.14\t0.66",
                "2\tENSG000002\tATRX\tX\t-\t1300\t1400\t1100\t1200\t1500\t1600\t15,0\t5,0\t2,4\t18,20\t0.0002\t0.002\t0.75,NA\t0.10,0.16\t0.62",
                "3\tENSG000003\tMTND1\tMT\t+\t2300\t2400\t2100\t2200\t2500\t2600\t12,14\t2,3\t3,2\t15,16\t0.0005\t0.005\t0.85,0.82\t0.17,0.11\t0.69",
            ]
            with open(se_path, "w", encoding="utf-8") as f:
                f.write("\n".join(rows) + "\n")

            df = load_rmats_data(tmpdir, min_junction_reads=10, filter_noise=False)
            self.assertEqual(df.height, 3)
            by_sym = {r["geneSymbol"]: r for r in df.to_dicts()}
            self.assertTrue(by_sym["ATRX"]["coordinates"].startswith("X:"))
            self.assertTrue(by_sym["MTND1"]["coordinates"].startswith("MT:"))
            self.assertEqual(by_sym["ATRX"]["inc_level_1"], "0.75,NA")
            # delta_psi = treatment(IncLevel2) - control(IncLevel1) = -IncLevelDifference
            self.assertAlmostEqual(by_sym["GENE1"]["delta_psi"], -0.66, places=4)

    def test_merger_preserves_at_genes_and_dotted_symbols(self):
        df_deg = pl.DataFrame(
            {
                "gene_id": [
                    "ENSG00000149311.18",
                    "ENSG00000100001.5",
                    "ENSG00000100002.2",
                    "AT1G01010.1",
                    "ENSG00000999991.1",
                    "ENSG00000999992.1",
                ],
                # Simulate DEG table without mapped symbols (geneSymbol == gene_id) except dotted symbol
                "geneSymbol": [
                    "ENSG00000149311.18",
                    "ENSG00000100001.5",
                    "NKX2.1",
                    "AT1G01010.1",
                    "NA",
                    "NA",
                ],
                "log2FoldChange": [1.5, -0.8, 2.1, 1.2, 1.4, -1.7],
                "deg_pvalue": [0.001] * 6,
                "deg_fdr": [0.01] * 6,
            }
        )
        df_rmats = pl.DataFrame(
            {
                "gene_id": [
                    "ENSG00000149311.18",
                    "ENSG00000149311.18",
                    "ENSG00000100001.5",
                    "ENSG00000100002.2",
                    "AT1G01010.1",
                    "ENSG00000999991.1",
                    "ENSG00000999992.1",
                ],
                "geneSymbol": [
                    "ATM",
                    "ATM",
                    "ATP5F1A",
                    "NKX2.1",
                    "NAC001",
                    "NA",
                    "NA",
                ],
                "event_type": ["SE", "SE", "RI", "SE", "SE", "SE", "SE"],
                # Two ATM events with tied as_fdr=0.0: -0.65 has larger |delta_psi| than +0.20
                "delta_psi": [0.20, -0.65, 0.35, -0.40, 0.25, 0.30, -0.35],
                "as_pvalue": [0.0, 0.0, 0.001, 0.002, 0.001, 0.001, 0.001],
                "as_fdr": [0.0, 0.0, 0.005, 0.01, 0.005, 0.01, 0.01],
                "coordinates": [
                    "chr11:100-200:300-400:500-600:+",
                    "chr11:100-200:700-800:900-1000:+",
                    "chr18:100-200:200-300:300-400:-",
                    "chr14:100-200:300-400:500-600:+",
                    "1:100-200:300-400:500-600:+",
                    "chr1:100-200:300-400:500-600:+",
                    "chr2:100-200:300-400:500-600:+",
                ],
                "inc_counts": [50] * 7,
                "exc_counts": [50] * 7,
            }
        )

        merged = merge_deg_and_rmats(df_deg, df_rmats, deduplicate_genes=True, filter_noise=False)
        by_sym = {r["geneSymbol"]: r for r in merged.to_dicts()}

        # Human AT* genes preserved and mapped properly
        self.assertIn("ATM", by_sym)
        self.assertIn("ATP5F1A", by_sym)
        # Dotted human symbol preserved intact
        self.assertIn("NKX2.1", by_sym)
        # Arabidopsis AGI mapped to NAC001
        self.assertIn("NAC001", by_sym)
        # Tie-breaker on ATM as_fdr=0.0 selects delta_psi = -0.65 (|dPSI|=0.65 > 0.20)
        self.assertAlmostEqual(by_sym["ATM"]["delta_psi"], -0.65, places=4)
        self.assertEqual(by_sym["ATM"]["splicing_status"], "Exclusion")
        # Distinct unannotated 'NA' genes must fall back to unique gene_id instead of collapsing
        self.assertIn("ENSG00000999991.1", by_sym)
        self.assertIn("ENSG00000999992.1", by_sym)

    def test_isoform_annotator_plus_and_minus_strand_translation_and_nmd(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta_path = os.path.join(tmpdir, "ref.fa")
            gtf_path = os.path.join(tmpdir, "ref.gtf")

            # Construct synthetic 2000 bp chromosome filled with 'C'
            genome = list("C" * 2000)

            def put_1based(start1: int, seq: str):
                genome[start1 - 1 : start1 - 1 + len(seq)] = list(seq)

            # ------------------------------------------------------------------
            # Gene 1 (+ strand): GENE_PLUS (Transcript TX_PLUS)
            # Canonical constitutive exons:
            #   Exon 1: [101, 130] (30 nt = ATG + 9x GCT)
            #   Exon 2: [301, 360] (60 nt = 20x GCT)
            #   Exon 3: [501, 530] (30 nt = 9x GCT + TAA at 528..530)
            # Alternative cassette exon (not in canonical GTF):
            #   Alt Exon (rMATS 0-based [200, 208) -> 1-based [201, 208], 8 nt frameshift +2):
            #   Seq = "GCTGCTAA" -> spliced after Exon 1 (30 nt):
            #   Codon 11 = GCT (201..203), Codon 12 = GCT (204..206),
            #   Codon 13 = AA (207..208) + T (301) = AAT!
            #   Let's place an exact in-frame stop in Exon 2 right at 301..303 after +2 shift:
            #   Wait: 30 + 8 = 38 nt. Codon 13 uses nt 37,38 (207..208) + nt 39 (pos 301).
            #   Codon 14 starts at nt 40..42 = genomic 302..304!
            #   In canonical frame (no 8 nt exon), genomic 301..306 is "GC" + "TAA" + "C" = "GCTAAC":
            #     Canonical codons: [301..303]="GCT" (Ala), [304..306]="AAC" (Asn) -> NO stop!
            #     Frameshifted (+8 nt) codons:
            #       Codon 13 = [207,208]+[301] = "GCG"
            #       Codon 14 = [302..304] = "CTA" ... wait: if [301..306] = "GTAAAC":
            #         Canonical: [301..303]="GTA" (Val), [304..306]="AAC" (Asn) -> productive!
            #         Frameshifted (+8 nt):
            #           Codon 13 = [207,208]="GC" + [301]="G" -> "GCG" (Ala)
            #           Codon 14 = [302..304] = "TAA" (STOP!) at spliced mRNA nt 42!
            #   Last EJC in spliced inclusion mRNA (Exon1=30, Alt=8, Exon2=60, Exon3=30):
            #     Junctions after nt 30, nt 38, nt 98 -> last_ejc = 98!
            #     Distance to last EJC = 98 - 42 = 56 nt (> 50 nt -> NMD Sensitive!)
            # ------------------------------------------------------------------
            ex1_seq = "ATG" + ("GCT" * 9)  # 30 nt
            alt_plus_seq = "GCTGGCGC"  # 8 nt (rMATS 0-based [200, 208) -> 1-based [201, 208])
            ex2_seq = "GTAAAC" + ("GCT" * 18)  # 6 + 54 = 60 nt
            ex3_seq = ("GCT" * 9) + "TAA"  # 30 nt

            put_1based(101, ex1_seq)
            put_1based(201, alt_plus_seq)
            put_1based(301, ex2_seq)
            put_1based(501, ex3_seq)

            # ------------------------------------------------------------------
            # Gene 2 (+ strand): GENE_NEAR_EJC (PTC <= 50 nt upstream of last EJC -> NMD Evading)
            # Same structure, except in Exon 2 the shifted TAA is placed near the end of Exon 2:
            #   Exon 1: [701, 730] (30 nt)
            #   Alt Exon: [801, 808] (8 nt, rMATS 0-based [800, 808))
            #   Exon 2: [901, 960] (60 nt = ("GCT" * 16) + "GTAAAC" + ("GCT" * 2)):
            #     Canonical: 16x GCT + GTA + AAC + 2x GCT -> productive!
            #     Shifted (+8 nt): stop at 38 + 48 + 4 = nt 90; last_ejc = 98 -> dist = 8 nt <= 50 nt!
            #   Exon 3: [1001, 1030] (30 nt)
            # ------------------------------------------------------------------
            ex2_near_seq = ("GCT" * 16) + "GTAAAC" + ("GCT" * 2)  # 48 + 6 + 6 = 60 nt
            put_1based(701, ex1_seq)
            put_1based(801, alt_plus_seq)
            put_1based(901, ex2_near_seq)
            put_1based(1001, ex3_seq)

            # ------------------------------------------------------------------
            # Gene 3 (+ strand): GENE_POISON (Poison exon annotated in GTF; dPSI < 0 skips it & restores ORF!)
            # GTF has Exon 1 [1101,1130], Poison Exon [1151,1165] (15 nt = "GCT" + "TAA" + "GCTGCTGCT"),
            # Exon 2 [1201,1260] (60 nt = "GCT"*20), Exon 3 [1301,1330] (30 nt = "GCT"*9 + "TAA").
            # Inclusion has PTC at codon 12 (> 50 nt before last EJC at nt 105),
            # Exclusion (dPSI = -0.55) skips [1151,1165] (rMATS 0-based [1150, 1165)) -> full canonical ORF!
            # ------------------------------------------------------------------
            poison_seq = "GCTTAAGCTGCTGCT"  # 15 nt with in-frame TAA
            put_1based(1101, ex1_seq)
            put_1based(1151, poison_seq)
            put_1based(1201, "GCT" * 20)
            put_1based(1301, ex3_seq)

            # ------------------------------------------------------------------
            # Gene 4 (- strand): GENE_MINUS (Reverse-complement 3-exon gene + 8 nt frameshift exon)
            # Transcript order (5'->3' on '-' strand = high genomic to low genomic):
            #   Exon 1 (5'): [1801, 1830] (30 nt coding sense = ex1_seq)
            #   Alt Exon:    [1701, 1708] (8 nt coding sense = alt_plus_seq; rMATS 0-based [1700, 1708))
            #   Exon 2:      [1601, 1660] (60 nt coding sense = ex2_seq)
            #   Exon 3 (3'): [1501, 1530] (30 nt coding sense = ex3_seq)
            # ------------------------------------------------------------------
            put_1based(1801, _revcomp(ex1_seq))
            put_1based(1701, _revcomp(alt_plus_seq))
            put_1based(1601, _revcomp(ex2_seq))
            put_1based(1501, _revcomp(ex3_seq))

            with open(fasta_path, "w", encoding="utf-8") as f:
                f.write(">chr1\n")
                seq_str = "".join(genome)
                for idx in range(0, len(seq_str), 80):
                    f.write(seq_str[idx : idx + 80] + "\n")

            gtf_lines = [
                # GENE_PLUS (+ strand)
                'chr1\ttest\texon\t101\t130\t.\t+\t.\tgene_id "ENSG1"; gene_name "GENE_PLUS"; transcript_id "TX_PLUS";',
                'chr1\ttest\tCDS\t101\t130\t.\t+\t0\tgene_id "ENSG1"; gene_name "GENE_PLUS"; transcript_id "TX_PLUS";',
                'chr1\ttest\texon\t301\t360\t.\t+\t.\tgene_id "ENSG1"; gene_name "GENE_PLUS"; transcript_id "TX_PLUS";',
                'chr1\ttest\tCDS\t301\t360\t.\t+\t0\tgene_id "ENSG1"; gene_name "GENE_PLUS"; transcript_id "TX_PLUS";',
                'chr1\ttest\texon\t501\t530\t.\t+\t.\tgene_id "ENSG1"; gene_name "GENE_PLUS"; transcript_id "TX_PLUS";',
                'chr1\ttest\tCDS\t501\t527\t.\t+\t0\tgene_id "ENSG1"; gene_name "GENE_PLUS"; transcript_id "TX_PLUS";',
                # GENE_NEAR_EJC (+ strand)
                'chr1\ttest\texon\t701\t730\t.\t+\t.\tgene_id "ENSG2"; gene_name "GENE_NEAR_EJC"; transcript_id "TX_NEAR";',
                'chr1\ttest\tCDS\t701\t730\t.\t+\t0\tgene_id "ENSG2"; gene_name "GENE_NEAR_EJC"; transcript_id "TX_NEAR";',
                'chr1\ttest\texon\t901\t960\t.\t+\t.\tgene_id "ENSG2"; gene_name "GENE_NEAR_EJC"; transcript_id "TX_NEAR";',
                'chr1\ttest\tCDS\t901\t960\t.\t+\t0\tgene_id "ENSG2"; gene_name "GENE_NEAR_EJC"; transcript_id "TX_NEAR";',
                'chr1\ttest\texon\t1001\t1030\t.\t+\t.\tgene_id "ENSG2"; gene_name "GENE_NEAR_EJC"; transcript_id "TX_NEAR";',
                'chr1\ttest\tCDS\t1001\t1027\t.\t+\t0\tgene_id "ENSG2"; gene_name "GENE_NEAR_EJC"; transcript_id "TX_NEAR";',
                # GENE_POISON (+ strand, poison exon annotated in transcript)
                'chr1\ttest\texon\t1101\t1130\t.\t+\t.\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                'chr1\ttest\tCDS\t1101\t1130\t.\t+\t0\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                'chr1\ttest\texon\t1151\t1165\t.\t+\t.\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                'chr1\ttest\tCDS\t1151\t1165\t.\t+\t0\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                'chr1\ttest\texon\t1201\t1260\t.\t+\t.\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                'chr1\ttest\tCDS\t1201\t1260\t.\t+\t0\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                'chr1\ttest\texon\t1301\t1330\t.\t+\t.\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                'chr1\ttest\tCDS\t1301\t1327\t.\t+\t0\tgene_id "ENSG3"; gene_name "GENE_POISON"; transcript_id "TX_POISON";',
                # GENE_MINUS (- strand)
                'chr1\ttest\texon\t1801\t1830\t.\t-\t.\tgene_id "ENSG4"; gene_name "GENE_MINUS"; transcript_id "TX_MINUS";',
                'chr1\ttest\tCDS\t1801\t1830\t.\t-\t0\tgene_id "ENSG4"; gene_name "GENE_MINUS"; transcript_id "TX_MINUS";',
                'chr1\ttest\texon\t1601\t1660\t.\t-\t.\tgene_id "ENSG4"; gene_name "GENE_MINUS"; transcript_id "TX_MINUS";',
                'chr1\ttest\tCDS\t1601\t1660\t.\t-\t0\tgene_id "ENSG4"; gene_name "GENE_MINUS"; transcript_id "TX_MINUS";',
                'chr1\ttest\texon\t1501\t1530\t.\t-\t.\tgene_id "ENSG4"; gene_name "GENE_MINUS"; transcript_id "TX_MINUS";',
                'chr1\ttest\tCDS\t1504\t1530\t.\t-\t0\tgene_id "ENSG4"; gene_name "GENE_MINUS"; transcript_id "TX_MINUS";',
            ]
            with open(gtf_path, "w", encoding="utf-8") as f:
                f.write("\n".join(gtf_lines) + "\n")

            df_events = pl.DataFrame(
                {
                    "geneSymbol": ["GENE_PLUS", "GENE_NEAR_EJC", "GENE_POISON", "GENE_MINUS"],
                    "event_type": ["SE", "SE", "SE", "SE"],
                    # rMATS coordinates are 0-based half-open [start, end):
                    # [200, 208) -> 8 bp! Previously off-by-one treated 208-200+1 = 9 bp (in-frame)!
                    "coordinates": [
                        "chr1:100-130:200-208:300-360:+",
                        "chr1:700-730:800-808:900-960:+",
                        "chr1:1100-1130:1150-1165:1200-1260:+",
                        "chr1:1500-1530:1700-1708:1800-1830:-",
                    ],
                    "delta_psi": [0.45, 0.40, -0.55, 0.50],
                    "log2FoldChange": [1.2, 0.1, 0.2, -0.4],
                    "as_fdr": [0.001, 0.002, 0.001, 0.001],
                }
            )

            annotated = annotate_isoform_events(df_events, gtf_path=gtf_path, fasta_path=fasta_path)
            by_gene = {r["geneSymbol"]: r for _, r in annotated.iterrows()}

            # 1. GENE_PLUS: exact 8 nt frameshift (NOT 9 nt!), PTC at codon 14, 56 nt upstream of last EJC -> NMD Sensitive + Paradox
            g_plus = by_gene["GENE_PLUS"]
            self.assertIn("+8 nt", g_plus["cds_frame"])
            self.assertIn("Frame-Shift", g_plus["cds_frame"])
            self.assertIn("codon 14", g_plus["cds_frame"])
            self.assertEqual(g_plus["nmd_prediction"], "NMD Sensitive (>50 nt rule)")
            self.assertEqual(g_plus["impairment_tier"], "🔴 LoF / NMD Sensitive")
            self.assertIn("NMD Degradation Paradox", g_plus["primary_dysfunction_cause"])
            self.assertIn("56 nt upstream of terminal EJC", g_plus["ptc_position"])

            # 2. GENE_NEAR_EJC: PTC 8 nt upstream of last EJC (<= 50 nt) -> NMD Evading truncated protein
            g_near = by_gene["GENE_NEAR_EJC"]
            self.assertEqual(g_near["nmd_prediction"], "Escapes NMD (Terminal exon / <=50 nt)")
            self.assertEqual(g_near["impairment_tier"], "🟠 Truncated Protein (NMD Escape)")
            self.assertIn("8 nt to terminal EJC", g_near["ptc_position"])

            # 3. GENE_POISON: dPSI = -0.55 skips poison exon -> restores canonical ORF (Productive, NOT LoF!)
            g_poison = by_gene["GENE_POISON"]
            self.assertIn("Escapes NMD", g_poison["nmd_prediction"])
            self.assertEqual(g_poison["impairment_tier"], "🔵 Canonical ORF Preserved")
            self.assertIn("Canonical ORF Restored", g_poison["cds_frame"])

            # 4. GENE_MINUS: exact reverse-complement spliced translation on '-' strand -> 8 nt frameshift, NMD Sensitive
            g_minus = by_gene["GENE_MINUS"]
            self.assertIn("+8 nt", g_minus["cds_frame"])
            self.assertEqual(g_minus["nmd_prediction"], "NMD Sensitive (>50 nt rule)")
            self.assertEqual(g_minus["impairment_tier"], "🔴 LoF / NMD Sensitive")

    def test_deg_calculator_exact_bam_matching_and_collision_rejection(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            counts_path = os.path.join(tmpdir, "counts.txt")
            out_csv = os.path.join(tmpdir, "deg.csv")

            # Notice sample1.bam vs sample10.bam: substring matching would falsely match sample1.bam to sample10.bam!
            header = [
                "Geneid",
                "Chr",
                "Start",
                "End",
                "Strand",
                "Length",
                "outputs/02_aligned_bam/sample1.bam",
                "outputs/02_aligned_bam/sample2.bam",
                "outputs/02_aligned_bam/sample10.bam",
                "outputs/02_aligned_bam/sample20.bam",
            ]
            lines = [
                "# Program:featureCounts v2.1.1",
                "\t".join(header),
                "ENSG00001\tchr1\t100\t200\t+\t100\t100\t110\t800\t850",
                "ENSG00002\tchr1\t300\t400\t+\t100\t500\t520\t50\t60",
                "ENSG00003\tchr1\t500\t600\t+\t100\t200\t210\t205\t195",
            ]
            with open(counts_path, "w", encoding="utf-8") as f:
                f.write("\n".join(lines) + "\n")

            run_deg_analysis(
                counts_path,
                control_bams=["sample1.bam", "sample2.bam"],
                treatment_bams=["sample10.bam", "sample20.bam"],
                output_csv_path=out_csv,
                paired_samples=False,
            )
            df_res = pd.read_csv(out_csv).set_index("gene_id")
            self.assertGreater(df_res.loc["ENSG00001", "log2FoldChange"], 2.0)
            self.assertLess(df_res.loc["ENSG00002", "log2FoldChange"], -2.0)

            # Colliding basenames between control and treatment must raise RuntimeError
            with self.assertRaises(RuntimeError):
                run_deg_analysis(
                    counts_path,
                    control_bams=["inputs/control/sample1.bam"],
                    treatment_bams=["inputs/treatment/sample1.bam"],
                    output_csv_path=out_csv,
                )

    def test_fastp_parser_prefers_after_filtering_and_gtf_map(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fp_json = os.path.join(tmpdir, "sample_fastp.json")
            with open(fp_json, "w", encoding="utf-8") as f:
                json.dump(
                    {
                        "summary": {
                            "before_filtering": {"read1_mean_length": 150, "read2_mean_length": 150},
                            "after_filtering": {"read1_mean_length": 138, "read2_mean_length": 136},
                        }
                    },
                    f,
                )
            self.assertEqual(get_mean_read_length_from_fastp([fp_json]), 137)

            gtf_file = os.path.join(tmpdir, "mini.gtf")
            with open(gtf_file, "w", encoding="utf-8") as f:
                f.write(
                    '1\tensembl\tgene\t100\t500\t.\t+\t.\tgene_id "ENSG00000149311.18"; gene_name "ATM";\n'
                )
            gmap = parse_gtf_gene_map(gtf_file)
            self.assertEqual(gmap["ENSG00000149311"], "ATM")

            deg_tsv = os.path.join(tmpdir, "deg.tsv")
            with open(deg_tsv, "w", encoding="utf-8") as f:
                f.write("gene_id\tlog2FoldChange\tpadj\nENSG00000149311.18\t1.8\t0.001\n")
            df_deg = load_deg_data(deg_tsv, gtf_path=gtf_file, filter_noise=False)
            self.assertEqual(df_deg["geneSymbol"].to_list(), ["ATM"])

    def test_offline_gmt_enrichment(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            gmt_path = os.path.join(tmpdir, "custom_GO.gmt")
            with open(gmt_path, "w", encoding="utf-8") as f:
                f.write("RNA_Splicing\tdesc\tATM\tBRCA1\tSRSF4\tSF3B1\tU2AF1\n")
                f.write("Cytoskeleton\tdesc\tACTB\tTUBB\tVIM\tDES\n")

            df_enr = fetch_enrichment(
                ["ATM", "BRCA1", "SRSF4"],
                gene_sets=["GO_Biological_Process_2023"],
                top_n=10,
                local_gmt_path=gmt_path,
            )
            self.assertFalse(df_enr.empty)
            self.assertEqual(df_enr.iloc[0]["Term"], "RNA_Splicing")
            self.assertEqual(df_enr.iloc[0]["Overlap"], "3/5")

    def test_replicate_na_alignment_and_html_js_execution(self):
        # 1. Verify _parse_replicate_values preserves positional None on 'NA'
        parsed_psi = _parse_replicate_values("0.85,NA,0.88", float)
        self.assertEqual(parsed_psi, [0.85, None, 0.88])

        with tempfile.TemporaryDirectory() as tmpdir:
            gmt_path = os.path.join(tmpdir, "local.gmt")
            with open(gmt_path, "w", encoding="utf-8") as f:
                f.write("DNA_Damage_Response\tdesc\tATM\tBRCA1\tSLIDER_GENE\tATR\tRAD51\tCHEK2\n")

            html_path = os.path.join(tmpdir, "gensplice_report.html")

            # Include all 5 splicing event classes (SE, RI, MXE, A5SS, A3SS), 'NA' replicate,
            # negative dPSI target, and slider-reachable candidate (dPSI=0.04)
            df_events = pl.DataFrame(
                {
                    "geneSymbol": ["ATM", "BRCA1", "ADAM15", "SRSF4", "PDLIM7", "SLIDER_GENE"],
                    "gene_id": ["ENSG1", "ENSG2", "ENSG3", "ENSG4", "ENSG5", "ENSG6"],
                    "event_type": ["SE", "RI", "MXE", "A5SS", "A3SS", "SE"],
                    "delta_psi": [-0.62, 0.45, 0.67, 0.35, -0.50, 0.04],
                    "as_pvalue": [1e-6, 1e-5, 1e-6, 1e-4, 1e-5, 0.01],
                    "as_fdr": [1e-5, 1e-4, 1e-5, 1e-3, 1e-4, 0.02],
                    "coordinates": [
                        "11:1000-1100:1300-1400:1600-1700:+",
                        "17:2000-2100:2000-2500:2400-2500:-",
                        "1:3000-3100:3300-3400:3600-3700:3900-4000:+",
                        "1:5000-5200:4500-4700:4500-4620:+",
                        "5:6000-6100:6300-6500:6380-6500:+",
                        "2:7000-7100:7300-7400:7600-7700:+",
                    ],
                    "inc_counts": [45, 38, 60, 30, 25, 22],
                    "exc_counts": [55, 20, 15, 12, 40, 20],
                    "inc_level_1": [
                        "0.85,NA,0.88",
                        "0.20,0.22,0.21",
                        "0.15,0.18,0.16",
                        "0.30,0.32,0.31",
                        "0.70,0.72,0.71",
                        "0.50,0.51,0.50",
                    ],
                    "inc_level_2": [
                        "0.24,0.25,0.24",
                        "0.66,0.65,0.67",
                        "0.82,0.84,0.83",
                        "0.65,0.67,0.66",
                        "0.20,0.22,0.21",
                        "0.54,0.55,0.54",
                    ],
                    "ijc_sample_1": ["20,0,25", "10,12,11", "8,9,8", "15,16,14", "30,28,32", "11,10,12"],
                    "sjc_sample_1": ["3,0,3", "40,38,39", "45,42,44", "35,34,36", "12,11,13", "11,10,12"],
                    "ijc_sample_2": ["6,7,6", "32,30,34", "50,52,48", "30,32,31", "8,9,7", "12,13,12"],
                    "sjc_sample_2": ["19,21,20", "16,15,17", "10,11,9", "16,15,16", "32,34,30", "10,10,11"],
                    "log2FoldChange": [0.2, 1.1, -0.3, 0.4, -0.1, 0.05],
                    "deg_pvalue": [0.4, 0.001, 0.3, 0.2, 0.6, 0.8],
                    "deg_fdr": [0.6, 0.01, 0.5, 0.4, 0.8, 0.9],
                    "splicing_status": [
                        "Exclusion",
                        "Inclusion",
                        "Inclusion",
                        "Inclusion",
                        "Exclusion",
                        "Non-Significant",
                    ],
                }
            )
            # Add a second splicing event on ATM so multi-event stacked Sashimi overview (evIdx = -1) is exercised
            df_second_atm = df_events.head(1).with_columns(
                [
                    pl.lit(0.28).alias("delta_psi"),
                    pl.lit(0.002).alias("as_fdr"),
                    pl.lit("11:2000-2100:2300-2420:2600-2700:+").alias("coordinates"),
                    pl.lit("Inclusion").alias("splicing_status"),
                ]
            )
            df_all_events = pl.concat([df_events, df_second_atm], how="vertical")

            # Temporarily place a local GMT in inputs/genesets only via monkeypatching fetch_enrichment default
            import visualizer.report_exporter as rep_mod

            orig_fetch = rep_mod.fetch_enrichment
            rep_mod.fetch_enrichment = lambda genes, gene_sets, top_n=30, **kwargs: orig_fetch(
                genes, gene_sets, top_n=top_n, local_gmt_path=gmt_path, **kwargs
            )
            try:
                export_html_report(
                    df_merged=df_events,
                    output_html_path=html_path,
                    delta_psi_cutoff=0.10,
                    as_fdr_cutoff=0.05,
                    df_all_events=df_all_events,
                    organism='Homo sapiens "GRCh38"',
                )
            finally:
                rep_mod.fetch_enrichment = orig_fetch

            self.assertTrue(os.path.exists(html_path))
            with open(html_path, "r", encoding="utf-8") as f:
                html = f.read()

            # Extract replicateProfilesMap JSON from script
            m_rep = re.search(r"const replicateProfilesMap = (\{.*?\});\n", html)
            self.assertIsNotNone(m_rep)
            rep_map = json.loads(m_rep.group(1))
            atm_ctrl = rep_map["ATM"][0]["ctrl_samples"]
            self.assertEqual(len(atm_ctrl), 3)
            self.assertEqual(atm_ctrl[0]["psi"], 0.85)
            self.assertEqual(atm_ctrl[0]["ijc"], 20)
            self.assertIsNone(atm_ctrl[1]["psi"])
            self.assertEqual(atm_ctrl[1]["ijc"], 0)
            self.assertEqual(atm_ctrl[2]["psi"], 0.88)
            self.assertEqual(atm_ctrl[2]["ijc"], 25)

            # Slider-reachable candidate (SLIDER_GENE, |dPSI|=0.04, FDR=0.02) must be preserved in sashimiEventsMap & replicateProfilesMap
            self.assertIn("SLIDER_GENE", rep_map)

            # Execute actual dashboard JavaScript inside Node.js VM if node is installed
            node_bin = "/opt/homebrew/bin/node" if os.path.exists("/opt/homebrew/bin/node") else "node"
            try:
                node_ver = subprocess.run([node_bin, "--version"], capture_output=True, text=True)
                has_node = node_ver.returncode == 0
            except FileNotFoundError:
                has_node = False

            if has_node:
                scripts = re.findall(r"<script>(.*?)</script>", html, flags=re.DOTALL)
                self.assertGreaterEqual(len(scripts), 1)
                dashboard_js = scripts[-1]

                harness_js = r"""
const fs = require('fs');
const vm = require('vm');
const jsCode = fs.readFileSync(process.argv[2], 'utf8');

const elements = {};
function makeElem(id) {
    return {
        id,
        value: id === 'psi-slider' ? '0.10' : (id === 'fdr-slider' ? '0.050' : ''),
        innerHTML: '',
        textContent: '',
        style: {},
        options: [],
        disabled: false,
        offsetWidth: 100,
        layout: {},
        classList: { add(){}, remove(){} },
        appendChild(child) { this.options.push(child); },
        setAttribute() {},
        addEventListener() {},
        querySelectorAll() { return []; },
        on() {}
    };
}
const document = {
    getElementById(id) {
        if (!elements[id]) elements[id] = makeElem(id);
        return elements[id];
    },
    createElement(tag) { return makeElem(tag); },
    querySelectorAll() { return []; },
    addEventListener() {},
    body: { appendChild(){}, removeChild(){} }
};
const plotlyCalls = [];
const Plotly = {
    newPlot(div, traces, layout) { plotlyCalls.push({fn: 'newPlot', id: div.id, traces: traces.length, shapes: (layout.shapes || []).length}); },
    react(div, traces, layout) { plotlyCalls.push({fn: 'react', id: div.id, traces: traces.length, title: layout && layout.title}); },
    relayout() {},
    Plots: { resize(){} }
};
const sandbox = {
    window: { Plotly, addEventListener(){} },
    document,
    Plotly,
    plotlyCalls,
    console,
    setTimeout(fn) { fn(); },
    clearTimeout() {},
    fetch: async () => ({ ok: false, status: 503, json: async () => ({}) }),
    Blob: function(){},
    URL: { createObjectURL: () => '' },
    alert() {}
};
vm.createContext(sandbox);
vm.runInContext(jsCode + `
;globalThis.__testRun = function() {
    updateThresholds();
    // Render Sashimi across ALL 5 splicing classes + multi-event stacked overview (evIdx = -1 on ATM)
    ['ATM', 'BRCA1', 'ADAM15', 'SRSF4', 'PDLIM7', 'SLIDER_GENE'].forEach(sym => {
        renderSashimiPlot(sym, 0);
        renderReplicateProfile(sym, 0);
    });
    renderSashimiPlot('ATM', -1);
    const multiEventShapes = plotlyCalls.filter(c => c.id === 'plotly-sashimi-div').slice(-1)[0].shapes;

    // Test Enrichment at initial cutoffs (ATM & BRCA1 active -> 2/6 overlap on DNA_Damage_Response)
    generateEnrichment();
    const initialGo = JSON.parse(JSON.stringify(currentGoData));

    // Loosen PSI cutoff to 0.03 -> SLIDER_GENE (dPSI=0.04) becomes active via candidateGenes -> 3/6 overlap!
    document.getElementById('psi-slider').value = '0.03';
    updateThresholds();
    generateEnrichment();
    const loosenedGo = JSON.parse(JSON.stringify(currentGoData));

    // Tighten PSI cutoff to 0.65 -> only ADAM15 (dPSI=0.67) remains active, which is NOT in DNA_Damage_Response!
    // Must return [] (honest empty result), NEVER the fake fallback returning unmatched pathways!
    document.getElementById('psi-slider').value = '0.65';
    updateThresholds();
    generateEnrichment();
    const unmatchedGo = JSON.parse(JSON.stringify(currentGoData));

    // Set PSI cutoff to 0.60 -> ATM (-0.62) and ADAM15 (+0.67) active -> 1/6 overlap (NOT 1/2!)
    document.getElementById('psi-slider').value = '0.60';
    updateThresholds();
    generateEnrichment();
    const subsetGo = JSON.parse(JSON.stringify(currentGoData));

    return {
        initialGo,
        loosenedGo,
        unmatchedGo,
        subsetGo,
        multiEventShapes,
        sashimiCalls: plotlyCalls.filter(c => c.id === 'plotly-sashimi-div').length
    };
};`, sandbox);

const out = sandbox.__testRun();
console.log(JSON.stringify(out));
"""
                js_file = Path(tmpdir) / "dashboard.js"
                runner_file = Path(tmpdir) / "runner.js"
                js_file.write_text(dashboard_js, encoding="utf-8")
                runner_file.write_text(harness_js, encoding="utf-8")

                proc = subprocess.run(
                    [node_bin, str(runner_file), str(js_file)],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                js_res = json.loads(proc.stdout.strip().splitlines()[-1])
                self.assertGreaterEqual(js_res["sashimiCalls"], 7)
                self.assertGreaterEqual(js_res["multiEventShapes"], 6)
                self.assertEqual(len(js_res["initialGo"]), 1)
                self.assertEqual(js_res["initialGo"][0]["overlap"], "2/6")
                self.assertEqual(len(js_res["loosenedGo"]), 1)
                self.assertEqual(js_res["loosenedGo"][0]["overlap"], "3/6")
                self.assertEqual(js_res["unmatchedGo"], [])
                self.assertEqual(len(js_res["subsetGo"]), 1)
                self.assertEqual(js_res["subsetGo"][0]["overlap"], "1/6")

    def test_fastq_detector_multilane_and_single_end_replicates(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)

            # 1. Multi-lane Illumina files (_L001 + _L002 with _001 suffix) must group into 1 biological replicate
            lane_dir = tmp_path / "multilane"
            lane_dir.mkdir()
            for fname in [
                "CtrlA_S1_L001_R1_001.fastq.gz",
                "CtrlA_S1_L002_R1_001.fastq.gz",
                "CtrlA_S1_L001_R2_001.fastq.gz",
                "CtrlA_S1_L002_R2_001.fastq.gz",
            ]:
                (lane_dir / fname).write_text("", encoding="utf-8")

            res_lane = detect_fastq_samples_in_dir(str(lane_dir), "control")
            self.assertEqual(len(res_lane), 1)
            s0 = res_lane[0]
            self.assertEqual(s0["read_type"], "paired")
            self.assertEqual(s0["status"], "paired")
            self.assertEqual(s0["lane_count"], 2)
            self.assertEqual(len(s0["read1_lanes"]), 2)
            self.assertEqual(len(s0["read2_lanes"]), 2)

            # 2. Single-end biological replicates (ctrl_rep_1.fq.gz, _2, _3) must NOT mispair _1 & _2 + orphan _3!
            se_dir = tmp_path / "single_end_reps"
            se_dir.mkdir()
            for fname in ["ctrl_rep_1.fq.gz", "ctrl_rep_2.fq.gz", "ctrl_rep_3.fq.gz"]:
                (se_dir / fname).write_text("", encoding="utf-8")

            res_se = detect_fastq_samples_in_dir(str(se_dir), "control")
            self.assertEqual(len(res_se), 3)
            self.assertTrue(all(s["read_type"] == "single" and s["status"] == "single_end" for s in res_se))

            # 3. SRA paired-end (_1 / _2) must be recognized as paired-end
            sra_dir = tmp_path / "sra_pe"
            sra_dir.mkdir()
            for fname in [
                "SRR1039508_1.fq.gz",
                "SRR1039508_2.fq.gz",
                "SRR1039509_1.fq.gz",
                "SRR1039509_2.fq.gz",
            ]:
                (sra_dir / fname).write_text("", encoding="utf-8")

            res_sra = detect_fastq_samples_in_dir(str(sra_dir), "treatment")
            self.assertEqual(len(res_sra), 2)
            self.assertTrue(all(s["read_type"] == "paired" and s["status"] == "paired" for s in res_sra))

            # 4. Explicit read_type_override="single" forces _1 / _2 replicates to be treated as single-end
            res_override = detect_fastq_samples_in_dir(str(sra_dir), "treatment", read_type_override="single")
            self.assertEqual(len(res_override), 4)
            self.assertTrue(all(s["read_type"] == "single" and s["status"] == "single_end" for s in res_override))

    def test_minus_strand_mxe_and_flanking_junction_transcript_selection(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta_path = os.path.join(tmpdir, "ref.fa")
            gtf_path = os.path.join(tmpdir, "ref.gtf")

            genome = list("C" * 2200)

            def put_1based(start1: int, seq: str):
                genome[start1 - 1 : start1 - 1 + len(seq)] = list(seq)

            ex1_seq = "ATG" + ("GCT" * 9)  # 30 nt
            alt_frameshift_seq = "GCTGGCGC"  # 8 nt
            alt_inframe_seq = "GCT" * 5  # 15 nt
            ex2_seq = "GTAAAC" + ("GCT" * 18)  # 60 nt (stop at codon 14 when preceded by 38 nt)
            ex3_seq = ("GCT" * 9) + "TAA"  # 30 nt

            # ------------------------------------------------------------------
            # Part A: Minus-strand MXE (GENE_MXE_MINUS on '-' strand)
            # In rMATS MXE on '-' strand:
            #   IncLevel / IJC = 2ndExon (ex2b, higher genomic coords [1701, 1708] = 8 nt frameshift)
            #   Skipping / SJC = 1stExon (ex2a, lower genomic coords [1681, 1695] = 15 nt in-frame)
            # ------------------------------------------------------------------
            put_1based(1801, _revcomp(ex1_seq))
            put_1based(1701, _revcomp(alt_frameshift_seq))
            put_1based(1681, _revcomp(alt_inframe_seq))
            put_1based(1601, _revcomp(ex2_seq))
            put_1based(1501, _revcomp(ex3_seq))

            # ------------------------------------------------------------------
            # Part B: Flanking-junction-aware transcript selection (GENE_MULTI_TX on '+' strand)
            #   TX_WRONG_CANON has MANE_Select tag and longer CDS (150 nt: [101,160] + [401,490]),
            #   but does NOT share flanking splice sites of cassette event chr1:200-230:250-258:300-360:+.
            #   TX_FLANK_MATCH has exons [201,230], [301,360], [501,530] matching BOTH flanking junctions!
            # ------------------------------------------------------------------
            put_1based(101, "ATG" + ("GCT" * 19))  # 60 nt
            put_1based(401, ("GCT" * 29) + "TAA")  # 90 nt
            put_1based(201, ex1_seq)
            put_1based(251, alt_frameshift_seq)
            put_1based(301, ex2_seq)
            put_1based(501, ex3_seq)

            with open(fasta_path, "w", encoding="utf-8") as f:
                f.write(">chr1\n")
                seq_str = "".join(genome)
                for idx in range(0, len(seq_str), 80):
                    f.write(seq_str[idx : idx + 80] + "\n")

            gtf_lines = [
                # GENE_MXE_MINUS ('-' strand, canonical GTF includes 15 nt in-frame ex2a [1681,1695])
                'chr1\ttest\texon\t1801\t1830\t.\t-\t.\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                'chr1\ttest\tCDS\t1801\t1830\t.\t-\t0\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                'chr1\ttest\texon\t1681\t1695\t.\t-\t.\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                'chr1\ttest\tCDS\t1681\t1695\t.\t-\t0\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                'chr1\ttest\texon\t1601\t1660\t.\t-\t.\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                'chr1\ttest\tCDS\t1601\t1660\t.\t-\t0\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                'chr1\ttest\texon\t1501\t1530\t.\t-\t.\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                'chr1\ttest\tCDS\t1504\t1530\t.\t-\t0\tgene_id "ENSG_MXE"; gene_name "GENE_MXE_MINUS"; transcript_id "TX_MXE";',
                # GENE_MULTI_TX: TX_WRONG_CANON (MANE_Select, incompatible junctions)
                'chr1\ttest\texon\t101\t160\t.\t+\t.\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_WRONG_CANON"; tag "MANE_Select";',
                'chr1\ttest\tCDS\t101\t160\t.\t+\t0\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_WRONG_CANON"; tag "MANE_Select";',
                'chr1\ttest\texon\t401\t490\t.\t+\t.\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_WRONG_CANON"; tag "MANE_Select";',
                'chr1\ttest\tCDS\t401\t487\t.\t+\t0\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_WRONG_CANON"; tag "MANE_Select";',
                # GENE_MULTI_TX: TX_FLANK_MATCH (compatible flanking splice sites 230 and 301)
                'chr1\ttest\texon\t201\t230\t.\t+\t.\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_FLANK_MATCH";',
                'chr1\ttest\tCDS\t201\t230\t.\t+\t0\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_FLANK_MATCH";',
                'chr1\ttest\texon\t301\t360\t.\t+\t.\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_FLANK_MATCH";',
                'chr1\ttest\tCDS\t301\t360\t.\t+\t0\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_FLANK_MATCH";',
                'chr1\ttest\texon\t501\t530\t.\t+\t.\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_FLANK_MATCH";',
                'chr1\ttest\tCDS\t501\t527\t.\t+\t0\tgene_id "ENSG_MTX"; gene_name "GENE_MULTI_TX"; transcript_id "TX_FLANK_MATCH";',
            ]
            with open(gtf_path, "w", encoding="utf-8") as f:
                f.write("\n".join(gtf_lines) + "\n")

            df_test = pl.DataFrame(
                {
                    "geneSymbol": ["GENE_MXE_MINUS", "GENE_MXE_MINUS", "GENE_MULTI_TX"],
                    "event_type": ["MXE", "MXE", "SE"],
                    "coordinates": [
                        "chr1:1600-1660:1680-1695:1700-1708:1800-1830:-",
                        "chr1:1600-1660:1680-1695:1700-1708:1800-1830:-",
                        "chr1:200-230:250-258:300-360:+",
                    ],
                    "delta_psi": [0.60, -0.60, 0.50],
                    "log2FoldChange": [0.1, 0.1, 0.2],
                    "as_fdr": [0.001, 0.001, 0.001],
                }
            )
            annotated = annotate_isoform_events(df_test, gtf_path=gtf_path, fasta_path=fasta_path)

            # Row 0: '-' strand MXE with dPSI = +0.60 -> favors 2ndExon [1701,1708] (8 nt frameshift -> NMD Sensitive!)
            r_mxe_inc = annotated.iloc[0]
            self.assertEqual(r_mxe_inc["nmd_prediction"], "NMD Sensitive (>50 nt rule)")
            self.assertIn("Frame-Shift", r_mxe_inc["cds_frame"])

            # Row 1: '-' strand MXE with dPSI = -0.60 -> favors 1stExon [1681,1695] (15 nt in-frame canonical ORF!)
            r_mxe_exc = annotated.iloc[1]
            self.assertIn("Escapes NMD", r_mxe_exc["nmd_prediction"])
            self.assertEqual(r_mxe_exc["impairment_tier"], "🔵 Canonical ORF Preserved")

            # Row 2: Flanking-junction-compatible transcript TX_FLANK_MATCH chosen over incompatible MANE_Select
            r_mtx = annotated.iloc[2]
            self.assertEqual(r_mtx["transcript_id"], "TX_FLANK_MATCH")
            self.assertEqual(r_mtx["nmd_prediction"], "NMD Sensitive (>50 nt rule)")

            # Verify Sashimi MXE '-' strand track assignment uses Exon 2B on Top (Inclusion) track
            fig_mxe = plot_exon_structure(
                "GENE_MXE_MINUS",
                "MXE",
                "chr1:1600-1660:1680-1695:1700-1708:1800-1830:-",
                inc_counts=80,
                exc_counts=15,
                delta_psi=0.60,
            )
            trace_texts = [
                txt
                for tr in fig_mxe.data
                for txt in (tr.text if isinstance(tr.text, (list, tuple)) else ([tr.text] if tr.text else []))
            ]
            self.assertIn("Exon 2B Reads: 80", trace_texts)
            self.assertIn("Exon 2A Reads: 15", trace_texts)

    def test_report_only_cli_and_metrics_summary(self):
        import sys
        import yaml

        repo_root = Path(__file__).resolve().parent.parent
        pipeline_script = repo_root / "run_pipeline.py"

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            ref_fa = tmp_path / "ref.fa"
            ref_gtf = tmp_path / "ref.gtf"
            ref_fa.write_text(">chr1\n" + ("ATG" + "GCT" * 59 + "TAA") + "\n", encoding="utf-8")
            ref_gtf.write_text(
                'chr1\ttest\texon\t1\t60\t.\t+\t.\tgene_id "ENSG1"; gene_name "SPLICE_ONLY"; transcript_id "TX1";\n'
                'chr1\ttest\tCDS\t1\t60\t.\t+\t0\tgene_id "ENSG1"; gene_name "SPLICE_ONLY"; transcript_id "TX1";\n'
                'chr1\ttest\texon\t121\t183\t.\t+\t.\tgene_id "ENSG1"; gene_name "SPLICE_ONLY"; transcript_id "TX1";\n'
                'chr1\ttest\tCDS\t121\t180\t.\t+\t0\tgene_id "ENSG1"; gene_name "SPLICE_ONLY"; transcript_id "TX1";\n',
                encoding="utf-8",
            )

            out_dir = tmp_path / "outputs"
            deg_dir = out_dir / "03_deg"
            rmats_dir = out_dir / "04_rmats"
            deg_dir.mkdir(parents=True)
            rmats_dir.mkdir(parents=True)

            # SPLICE_ONLY has near-zero log2FC (0.02, fdr=0.95) -> must NOT be dropped by filter_noise!
            # DEG_AND_AS has |log2FC| = 2.1, fdr = 0.001 -> significant DEG + AS
            # BG_GENE is non-significant background
            (deg_dir / "deg_result.csv").write_text(
                "gene_id,log2FoldChange,deg_pvalue,deg_fdr,stat_engine\n"
                "ENSG1,0.02,0.90,0.95,PyDESeq2 (Negative Binomial Wald)\n"
                "ENSG2,2.10,0.0001,0.001,PyDESeq2 (Negative Binomial Wald)\n"
                "ENSG3,-0.01,0.95,0.99,PyDESeq2 (Negative Binomial Wald)\n",
                encoding="utf-8",
            )

            se_rows = [
                "ID\tGeneID\tgeneSymbol\tchr\tstrand\texonStart_0base\texonEnd\tupstreamES\tupstreamEE\tdownstreamES\tdownstreamEE\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tPValue\tFDR\tIncLevel1\tIncLevel2\tIncLevelDifference",
                "1\tENSG1\tSPLICE_ONLY\tchr1\t+\t70\t85\t0\t60\t120\t183\t30,28\t5,4\t4,5\t29,31\t0.0001\t0.001\t0.85,0.87\t0.12,0.14\t0.73",
                "2\tENSG2\tDEG_AND_AS\tchr1\t+\t70\t85\t0\t60\t120\t183\t5,6\t25,28\t28,30\t5,4\t0.0002\t0.002\t0.16,0.17\t0.85,0.88\t-0.69",
                "3\tENSG3\tBG_GENE\tchr1\t+\t70\t85\t0\t60\t120\t183\t15,16\t15,14\t15,15\t15,15\t0.95\t0.98\t0.50,0.53\t0.50,0.50\t0.01",
            ]
            (rmats_dir / "SE.MATS.JC.txt").write_text("\n".join(se_rows) + "\n", encoding="utf-8")

            gmt_dir = tmp_path / "inputs" / "genesets"
            gmt_dir.mkdir(parents=True)
            (gmt_dir / "custom_GO.gmt").write_text(
                "Pathway_A\tdesc\tSPLICE_ONLY\tDEG_AND_AS\tG3\tG4\n", encoding="utf-8"
            )
            (gmt_dir / "custom_KEGG.gmt").write_text(
                "KEGG_Pathway_A\tdesc\tSPLICE_ONLY\tDEG_AND_AS\tG3\tG4\n", encoding="utf-8"
            )

            cfg_file = tmp_path / "config.yaml"
            cfg_data = {
                "reference": {
                    "organism": "human",
                    "fasta": str(ref_fa),
                    "gtf": str(ref_gtf),
                    "star_index": str(tmp_path / "star_idx"),
                },
                "inputs": {"base_dir": str(tmp_path / "inputs")},
                "splicing": {"min_junction_reads": 10, "delta_psi_cutoff": 0.10, "fdr_cutoff": 0.05},
                "outputs": {
                    "clean_fq": str(out_dir / "01_clean_fq"),
                    "aligned_bam": str(out_dir / "02_aligned_bam"),
                    "deg": str(deg_dir),
                    "rmats": str(rmats_dir),
                    "report": str(out_dir / "gensplice_report.html"),
                },
            }
            cfg_file.write_text(yaml.safe_dump(cfg_data), encoding="utf-8")

            res = subprocess.run(
                [sys.executable, str(pipeline_script), "--config", str(cfg_file), "--report-only"],
                cwd=str(tmp_path),
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertEqual(res.returncode, 0, msg=res.stdout + "\n" + res.stderr)
            self.assertTrue((out_dir / "gensplice_report.html").exists())
            metrics_path = out_dir / "manuscript_metrics_summary.json"
            prov_path = out_dir / "pipeline_provenance.json"
            self.assertTrue(metrics_path.exists())
            self.assertTrue(prov_path.exists())

            metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
            self.assertEqual(metrics["counts"]["splicing_significant_genes"], 2)
            self.assertEqual(metrics["counts"]["splicing_only_genes_non_deg"], 1)
            self.assertEqual(metrics["engines"]["deg_engine"], "PyDESeq2 (Negative Binomial Wald)")

    def test_pipeline_dry_run_preserves_existing_outputs(self):
        import gzip
        import sys
        import yaml

        repo_root = Path(__file__).resolve().parent.parent
        pipeline_script = repo_root / "run_pipeline.py"

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            ref_fa = tmp_path / "ref.fa"
            ref_gtf = tmp_path / "ref.gtf"
            ref_fa.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
            ref_gtf.write_text('chr1\ttest\texon\t1\t8\t.\t+\t.\tgene_id "G1";\n', encoding="utf-8")

            ctrl_dir = tmp_path / "inputs" / "control"
            treat_dir = tmp_path / "inputs" / "treatment"
            ctrl_dir.mkdir(parents=True)
            treat_dir.mkdir(parents=True)

            for fq in [
                ctrl_dir / "Rep1_R1.fastq.gz",
                ctrl_dir / "Rep1_R2.fastq.gz",
                treat_dir / "Rep1_R1.fastq.gz",
                treat_dir / "Rep1_R2.fastq.gz",
            ]:
                with gzip.open(fq, "wt", encoding="utf-8") as gf:
                    gf.write("@r1\nACGT\n+\nIIII\n")

            out_dir = tmp_path / "outputs"
            out_dir.mkdir(parents=True)
            ckpt_file = out_dir / "pipeline_checkpoint.json"
            ckpt_file.write_text('{"step2_fastp": {"status": "COMPLETED"}}', encoding="utf-8")

            cfg_file = tmp_path / "config.yaml"
            cfg_data = {
                "reference": {
                    "organism": "human",
                    "fasta": str(ref_fa),
                    "gtf": str(ref_gtf),
                    "star_index": str(tmp_path / "star_idx"),
                },
                "inputs": {
                    "base_dir": str(tmp_path / "inputs"),
                    "lib_type": "fr-firststrand",
                    "paired_samples": True,
                },
                "outputs": {
                    "clean_fq": str(out_dir / "01_clean_fq"),
                    "aligned_bam": str(out_dir / "02_aligned_bam"),
                    "deg": str(out_dir / "03_deg"),
                    "rmats": str(out_dir / "04_rmats"),
                },
            }
            cfg_file.write_text(yaml.safe_dump(cfg_data), encoding="utf-8")

            res = subprocess.run(
                [sys.executable, str(pipeline_script), "--config", str(cfg_file), "--dry-run"],
                capture_output=True,
                text=True,
                timeout=20,
            )
            self.assertEqual(res.returncode, 0, msg=res.stdout + "\n" + res.stderr)
            self.assertIn("Dry-run completed", res.stdout)
            # Existing checkpoint file must NOT be deleted or prompted during --dry-run!
            self.assertTrue(ckpt_file.exists())


if __name__ == "__main__":
    unittest.main()
