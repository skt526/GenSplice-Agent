#!/usr/bin/env python3
# ==============================================================================
# GenSplice-Agent Upstream Automated Pipeline Orchestrator (run_pipeline.py)
# ==============================================================================

import os
import sys
import json
import argparse
import subprocess
import shutil
import time
from pathlib import Path
from datetime import datetime

# Self-healing environment check: Re-execute under gensplice-agent conda python if system python is invoked
try:
    import pandas as pd
    import polars as pl
except ImportError:
    home_dir = os.path.expanduser("~")
    candidate_pythons = [
        os.path.join(home_dir, "miniconda3", "envs", "gensplice-agent", "bin", "python3"),
        os.path.join(home_dir, "miniforge3", "envs", "gensplice-agent", "bin", "python3"),
        os.path.join(home_dir, "anaconda3", "envs", "gensplice-agent", "bin", "python3"),
        "/root/miniconda3/envs/gensplice-agent/bin/python3",
        "/opt/conda/envs/gensplice-agent/bin/python3"
    ]
    target_python = None
    for cpy in candidate_pythons:
        if cpy and os.path.exists(cpy) and os.access(cpy, os.X_OK):
            target_python = cpy
            break

    if target_python and target_python != sys.executable:
        print(f"\033[1;33m⚠ Notice: Re-executing pipeline under GenSplice Conda Python ({target_python})...\033[0m")
        env = os.environ.copy()
        env_bin_dir = os.path.dirname(target_python)
        env["PATH"] = f"{env_bin_dir}:{env.get('PATH', '')}"
        env["CONDA_PREFIX"] = os.path.dirname(env_bin_dir)
        env["CONDA_DEFAULT_ENV"] = "gensplice-agent"
        os.execve(target_python, [target_python] + sys.argv, env)

# ANSI Terminal Formatting
BOLD = "\033[1m"
GREEN = "\033[1;32m"
CYAN = "\033[1;36m"
YELLOW = "\033[1;33m"
RED = "\033[1;31m"
RESET = "\033[0m"
DIM = "\033[2m"

CHECKPOINT_FILE = "outputs/pipeline_checkpoint.json"
STATUS_LOG_FILE = "outputs/pipeline_status.log"


def find_binary(tool_name: str) -> str:
    """
    Finds executable path for tool_name prioritizing gensplice-agent conda env.
    """
    home_dir = os.path.expanduser("~")
    conda_base = os.environ.get("CONDA_PREFIX", "")
    if conda_base:
        env_bin = os.path.join(conda_base, "bin", tool_name)
        if os.path.exists(env_bin) and os.access(env_bin, os.X_OK):
            return env_bin

    for possible_base in ["miniconda3", "miniforge3", "anaconda3", ".local"]:
        possible_bin = os.path.join(home_dir, possible_base, "envs", "gensplice-agent", "bin", tool_name)
        if os.path.exists(possible_bin) and os.access(possible_bin, os.X_OK):
            return possible_bin

    bin_path = shutil.which(tool_name)
    if bin_path:
        return bin_path

    return tool_name


def _probe_cli_version(tool_name: str, flag: str = "--version") -> str:
    tool_bin = find_binary(tool_name)
    if not tool_bin or not os.path.exists(tool_bin):
        return ""
    cmd = ([sys.executable, tool_bin] if tool_bin.endswith(".py") else [tool_bin]) + [flag]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=5)
        raw = (res.stdout or res.stderr or "").strip()
        if not raw:
            return ""
        first_line = next((ln.strip() for ln in raw.splitlines() if ln.strip()), "")
        return first_line[:60]
    except Exception:
        return ""


def collect_tool_versions() -> dict:
    """
    Collects exact software version provenance for reproducibility reporting.
    """
    versions = {
        "Python": sys.version.split()[0],
        "Polars": getattr(pl, "__version__", ""),
    }
    for mod_name, label in [("pydeseq2", "PyDESeq2"), ("gseapy", "gseapy"), ("pyfaidx", "pyfaidx")]:
        try:
            mod = __import__(mod_name)
            versions[label] = getattr(mod, "__version__", "installed")
        except Exception:
            pass

    for cli_tool, flag, label in [
        ("fastp", "--version", "fastp"),
        ("STAR", "--version", "STAR"),
        ("featureCounts", "-v", "featureCounts"),
        ("rmats.py", "--version", "rMATS"),
    ]:
        ver = _probe_cli_version(cli_tool, flag)
        if ver:
            versions[label] = ver
    return {k: v for k, v in versions.items() if v}


def concatenate_lane_files(lane_paths: list[str], dest_path: Path):
    """
    Concatenates multi-lane FASTQ/FASTQ.GZ segments stream-wise into a single biological replicate file.
    Per RFC 1952, multi-member gzip streams concatenate directly at the byte level without re-compression loss.
    """
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    with open(dest_path, "wb") as w_f:
        for lp in lane_paths:
            with open(lp, "rb") as r_f:
                shutil.copyfileobj(r_f, w_f, length=4 * 1024 * 1024)


def log_pipeline_status(message: str, status_log_file: str = STATUS_LOG_FILE):
    """
    Logs status with timestamp to pipeline_status.log.
    """
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    log_entry = f"[{timestamp}] {message}\n"
    os.makedirs(os.path.dirname(os.path.abspath(status_log_file)), exist_ok=True)
    with open(status_log_file, "a", encoding="utf-8") as f:
        f.write(log_entry)


def check_gzip_file_integrity(file_path: str) -> bool:
    """
    Checks if a gzipped file exists, is non-empty, and has valid gzip structure (no unexpected EOF).
    """
    if not file_path or not os.path.exists(file_path) or os.path.getsize(file_path) == 0:
        return False
    if not file_path.endswith(".gz") and not file_path.endswith(".gzip"):
        return True
    try:
        res = subprocess.run(["gzip", "-t", file_path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return res.returncode == 0
    except Exception:
        try:
            import gzip
            with gzip.open(file_path, "rb") as f:
                while f.read(1024 * 1024):
                    pass
            return True
        except Exception:
            return False


def load_checkpoint(checkpoint_file: str = CHECKPOINT_FILE) -> dict:
    if os.path.exists(checkpoint_file):
        try:
            with open(checkpoint_file, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            return {}
    return {}


def update_checkpoint(step_key: str, status: str = "COMPLETED", details: dict = None, checkpoint_file: str = CHECKPOINT_FILE, status_log_file: str = STATUS_LOG_FILE):
    checkpoint = load_checkpoint(checkpoint_file)
    checkpoint[step_key] = {
        "status": status,
        "timestamp": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "details": details or {}
    }
    os.makedirs(os.path.dirname(os.path.abspath(checkpoint_file)), exist_ok=True)
    with open(checkpoint_file, "w", encoding="utf-8") as f:
        json.dump(checkpoint, f, indent=2)
    log_pipeline_status(f"Step '{step_key}' status updated to {status}.", status_log_file=status_log_file)


def run_command_step(cmd_list, step_name: str, log_file=None):
    tool_name = cmd_list[0]
    tool_bin = find_binary(tool_name)

    # If binary is a python script (e.g. rmats.py), execute via sys.executable to bypass shebang issues
    if tool_bin.endswith(".py") or tool_name.endswith(".py"):
        exec_cmd = [sys.executable, tool_bin] + cmd_list[1:]
    else:
        exec_cmd = [tool_bin] + cmd_list[1:]

    print(f"  {DIM}Executing: {' '.join(exec_cmd)}{RESET}")
    start_time = time.time()

    executable_exists = os.path.exists(tool_bin)

    if not executable_exists:
        print(f"  {RED}✘ ERROR: Executable '{cmd_list[0]}' not found in PATH.{RESET}")
        print(f"  {RED}  Please activate the conda environment using: conda activate gensplice-agent{RESET}")
        sys.exit(1)

    try:
        if log_file:
            with open(log_file, "w") as f_out:
                subprocess.run(exec_cmd, stdout=f_out, stderr=subprocess.STDOUT, text=True, check=True)
        else:
            subprocess.run(exec_cmd, check=True)
        elapsed = time.time() - start_time
        print(f"  {GREEN}✔ Completed {step_name} in {elapsed:.2f}s.{RESET}")
        return True
    except subprocess.CalledProcessError as e:
        print(f"  {RED}✘ ERROR: Step '{step_name}' failed with return code {e.returncode}.{RESET}")
        sys.exit(e.returncode)


def export_summary_metrics_json(
    df_merged_report: pl.DataFrame,
    df_merged_all_events: pl.DataFrame,
    output_json_path: Path,
    log2fc_cutoff: float = 1.0,
    deg_fdr_cutoff: float = 0.05,
    dpsi_cutoff: float = 0.10,
    as_fdr_cutoff: float = 0.05,
    deg_engine: str = "Unknown",
    rmats_mode: str = "JC"
):
    """
    Exports deterministic summary metrics (expressed universe, DEG counts, splicing-only counts,
    event class distribution) to outputs/manuscript_metrics_summary.json for publication auditing.
    """
    if df_merged_report is None or df_merged_report.height == 0:
        return

    is_deg_sig = (pl.col("log2FoldChange").abs() >= log2fc_cutoff) & (pl.col("deg_fdr") <= deg_fdr_cutoff)
    has_as = pl.col("event_type").is_not_null() & (pl.col("event_type") != "None")
    is_as_sig = has_as & (pl.col("delta_psi").abs() >= dpsi_cutoff) & (pl.col("as_fdr") <= as_fdr_cutoff)

    n_total_genes = int(df_merged_report.height)
    n_deg_sig = int(df_merged_report.filter(is_deg_sig).height)
    n_as_quant_genes = int(df_merged_report.filter(has_as).height)
    n_as_sig_genes = int(df_merged_report.filter(is_as_sig).height)
    n_inc_genes = int(df_merged_report.filter(is_as_sig & (pl.col("delta_psi") > 0)).height)
    n_exc_genes = int(df_merged_report.filter(is_as_sig & (pl.col("delta_psi") < 0)).height)
    n_splicing_only = int(df_merged_report.filter(is_as_sig & ~is_deg_sig).height)
    n_both_deg_as = int(df_merged_report.filter(is_as_sig & is_deg_sig).height)

    n_all_events = 0
    event_breakdown = {}
    if df_merged_all_events is not None and df_merged_all_events.height > 0 and "event_type" in df_merged_all_events.columns:
        df_ev_valid = df_merged_all_events.filter(has_as)
        n_all_events = int(df_ev_valid.height)
        df_ev_sig = df_ev_valid.filter((pl.col("delta_psi").abs() >= dpsi_cutoff) & (pl.col("as_fdr") <= as_fdr_cutoff))
        for ev_cls in ["SE", "RI", "MXE", "A5SS", "A3SS"]:
            event_breakdown[ev_cls] = {
                "quantified_events": int(df_ev_valid.filter(pl.col("event_type") == ev_cls).height),
                "significant_events": int(df_ev_sig.filter(pl.col("event_type") == ev_cls).height),
            }

    payload = {
        "generated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "cutoffs": {
            "log2fc_cutoff": log2fc_cutoff,
            "deg_fdr_cutoff": deg_fdr_cutoff,
            "delta_psi_cutoff": dpsi_cutoff,
            "as_fdr_cutoff": as_fdr_cutoff,
            "delta_psi_definition": "Treatment - Control (-IncLevelDifference)",
        },
        "engines": {
            "deg_engine": deg_engine,
            "rmats_count_type": rmats_mode,
        },
        "counts": {
            "total_merged_genes": n_total_genes,
            "deg_significant_genes": n_deg_sig,
            "splicing_quantified_genes": n_as_quant_genes,
            "splicing_quantified_events_total": n_all_events,
            "splicing_significant_genes": n_as_sig_genes,
            "inclusion_favored_genes": n_inc_genes,
            "exclusion_favored_genes": n_exc_genes,
            "splicing_only_genes_non_deg": n_splicing_only,
            "dual_deg_and_splicing_genes": n_both_deg_as,
        },
        "event_type_breakdown": event_breakdown,
    }

    output_json_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_json_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)


def main():
    from core.config_loader import load_config
    from core.fastq_detector import scan_all_inputs
    from core.fastp_parser import get_mean_read_length_from_fastp

    print(f"{CYAN}{BOLD}")
    print("======================================================================")
    print("      GenSplice-Agent Upstream RNA-seq & Splicing Pipeline           ")
    print("======================================================================")
    print(f"{RESET}")

    parser = argparse.ArgumentParser(description="GenSplice-Agent Automated Upstream Pipeline Orchestrator")
    parser.add_argument("--config", default="config.yaml", help="Path to config.yaml")
    parser.add_argument("--skip-confirmation", "-y", action="store_true", help="Skip interactive terminal confirmation prompt")
    parser.add_argument("--dry-run", action="store_true", help="Print pipeline execution plan without running shell commands")
    parser.add_argument("--keep-outputs", action="store_true", help="Keep existing outputs directory without resetting")
    parser.add_argument(
        "--report-only",
        action="store_true",
        help="Regenerate HTML report and summary metrics directly from existing 03_deg and 04_rmats outputs"
    )
    args = parser.parse_args()

    if args.report_only:
        args.keep_outputs = True

    config = load_config(args.config)

    # --------------------------------------------------------------------------
    # Output Reset & Confirmation Warning (Clean is default unless --keep-outputs / --report-only)
    # --------------------------------------------------------------------------
    outputs_config = config.get("outputs", {})
    clean_fq_dir = Path(outputs_config.get("clean_fq", "./outputs/01_clean_fq"))
    aligned_bam_dir = Path(outputs_config.get("aligned_bam", "./outputs/02_aligned_bam"))
    deg_dir = Path(outputs_config.get("deg", "./outputs/03_deg"))
    rmats_dir = Path(outputs_config.get("rmats", "./outputs/04_rmats"))

    outputs_base_dir = clean_fq_dir.parent
    outputs_base_dir.mkdir(parents=True, exist_ok=True)
    checkpoint_file_path = str(outputs_base_dir / "pipeline_checkpoint.json")
    status_log_path = str(outputs_base_dir / "pipeline_status.log")

    def _has_real_artifacts(base_dir: Path) -> bool:
        if not base_dir.exists():
            return False
        for _, _, files in os.walk(base_dir):
            for fname in files:
                if fname not in (".gitkeep", ".DS_Store"):
                    return True
        return False

    def _clean_outputs_preserving_gitkeep(base_dir: Path):
        if not base_dir.exists():
            return
        for root, dirs, files in os.walk(base_dir, topdown=False):
            root_path = Path(root)
            for fname in files:
                if fname != ".gitkeep":
                    try:
                        (root_path / fname).unlink()
                    except OSError:
                        pass
            for dname in dirs:
                dpath = root_path / dname
                if dpath not in (clean_fq_dir, aligned_bam_dir, deg_dir, rmats_dir):
                    try:
                        if not any(dpath.iterdir()):
                            dpath.rmdir()
                    except OSError:
                        pass

    has_existing_outputs = _has_real_artifacts(outputs_base_dir)

    if not args.dry_run and has_existing_outputs and not args.keep_outputs:
        if not args.skip_confirmation:
            print(f"{RED}{BOLD}WARNING: Running GenSplice will reset the existing '{outputs_base_dir}/' directory.{RESET}")
            print(f"{YELLOW}{BOLD}Are you sure you want to proceed? [y/N]: {RESET}", end="")
            choice = input().strip().lower()
            if choice not in ['y', 'yes']:
                print("Pipeline execution cancelled by user. Exiting...")
                sys.exit(0)

        _clean_outputs_preserving_gitkeep(outputs_base_dir)

    checkpoint = {} if (args.dry_run or not args.keep_outputs) else load_checkpoint(checkpoint_file_path)

    def set_checkpoint(step_key: str, status: str = "COMPLETED", details: dict = None):
        update_checkpoint(step_key, status, details, checkpoint_file=checkpoint_file_path, status_log_file=status_log_path)

    ref_settings = config.get("reference", {})
    fasta_path = Path(ref_settings.get("fasta", ""))
    gtf_path = Path(ref_settings.get("gtf", ""))
    star_index_dir = Path(ref_settings.get("star_index", "./human-ref/star_index"))
    inputs_config = config.get("inputs", {})
    splicing_cfg = config.get("splicing", {})
    report_cfg = config.get("report", {})

    deg_result_csv = deg_dir / "deg_result.csv"
    deg_engine_recorded = None

    if not args.report_only:
        # ----------------------------------------------------------------------
        # Step 1: Input Validation & Hardware Resource Allocation
        # ----------------------------------------------------------------------
        print(f"\n{BOLD}[Step 1/6] Input Validation & Hardware Resource Allocation...{RESET}")

        import math
        cpu_cores = os.cpu_count() or 4
        threads_80pct = max(1, math.ceil(cpu_cores * 0.8))
        system_settings = config.get("system", {})
        cfg_assigned = system_settings.get("assigned_threads", 0)
        cfg_threads = config.get("threads", 0)

        if not cfg_assigned or cfg_assigned <= 0:
            if not cfg_threads or cfg_threads <= 0:
                allocated_threads = threads_80pct
            else:
                allocated_threads = min(cpu_cores, cfg_threads)
        else:
            allocated_threads = min(cpu_cores, cfg_assigned)

        print(f"  {GREEN}✔ CPU Cores Detected: {cpu_cores} | Allocated Threads (80% system capacity): {allocated_threads}{RESET}")
        print(f"  Reference FASTA: {fasta_path} ({'FOUND' if fasta_path.exists() else 'NOT FOUND'})")
        print(f"  Reference GTF:   {gtf_path} ({'FOUND' if gtf_path.exists() else 'NOT FOUND'})")

        if not fasta_path.exists() or not gtf_path.exists():
            print(f"  {RED}✘ Error: Reference FASTA or GTF file is missing. Please run './ref' first.{RESET}")
            sys.exit(1)

        inputs_base_dir = inputs_config.get("base_dir", "./inputs")
        read_type_cfg = str(inputs_config.get("read_type", "auto")).strip().lower()
        scan_res = scan_all_inputs(inputs_base_dir, read_type_override=read_type_cfg)
        summary = scan_res["summary"]
        samples = scan_res["all_samples"]

        print(f"\n  {BOLD}Sample Summary ({inputs_base_dir}):{RESET}")
        print(f"    - Total Detected Samples: {summary['total_samples']}")
        print(f"    - Control Samples:        {summary['control_count']}")
        print(f"    - Treatment Samples:      {summary['treatment_count']}")
        print(f"    - Paired-End Pairs:       {summary['paired_count']}")
        if summary.get("multi_lane_samples", 0) > 0:
            print(f"    - Multi-Lane Samples:     {summary['multi_lane_samples']} (lanes merged per biological replicate)")

        if summary['total_samples'] == 0:
            print(f"\n  {YELLOW}⚠ Warning: No FASTQ files found in {inputs_base_dir}/control or {inputs_base_dir}/treatment.{RESET}")
            sys.exit(1)

        print(f"\n  {BOLD}Detected FASTQ Sample Pairs:{RESET}")
        for s in samples:
            r1_name = os.path.basename(s['read1']) if s['read1'] else 'NONE'
            r2_name = os.path.basename(s['read2']) if s['read2'] else 'NONE'
            lane_note = f" [{s.get('lane_count', 1)} lanes]" if s.get("lane_count", 1) > 1 else ""
            print(f"    [{s['group'].upper()}] Sample: {s['sample_name']:<18} | R1: {r1_name:<25} | R2: {r2_name:<25} ({s['read_type']}{lane_note})")

        incomplete_samples = [s for s in samples if s.get("status") in ["unpaired_r1_only", "unpaired_r2_only"]]
        if incomplete_samples:
            print(f"\n  {RED}✘ ERROR: Incomplete paired-end FASTQ read pair(s) detected!{RESET}")
            for inc in incomplete_samples:
                missing_read = "Read 1 (R1)" if inc["status"] == "unpaired_r1_only" else "Read 2 (R2)"
                present_read = inc["read2_filename"] if inc["status"] == "unpaired_r1_only" else inc["read1_filename"]
                print(f"    - [{inc['group'].upper()}] Sample '{inc['sample_name']}': Missing {missing_read} (Present file: {present_read})")
            print(f"  {RED}  Please ensure both R1 and R2 files exist in {inputs_base_dir}/, or remove orphaned files.{RESET}")
            sys.exit(1)

        for d in [clean_fq_dir, aligned_bam_dir, deg_dir, rmats_dir]:
            d.mkdir(parents=True, exist_ok=True)

        if args.dry_run:
            print(f"\n{CYAN}{BOLD}Dry-run completed. All settings validated successfully.{RESET}")
            sys.exit(0)

        set_checkpoint("step1_validation", "COMPLETED")

        # ----------------------------------------------------------------------
        # Step 2: Quality Control & Trimming (fastp) with Multi-Lane Merging
        # ----------------------------------------------------------------------
        print(f"\n{BOLD}[Step 2/6] Quality Control & Trimming (fastp)...{RESET}")
        clean_samples = []
        fastp_json_paths = []

        step2_done = checkpoint.get("step2_fastp", {}).get("status") == "COMPLETED"

        for s in samples:
            s_name = s['sample_name']
            group = s['group']
            unique_s_name = s_name if s_name.lower().startswith(f"{group.lower()}_") else f"{group}_{s_name}"
            r1_lanes = s.get('read1_lanes') or ([s['read1']] if s.get('read1') else [])
            r2_lanes = s.get('read2_lanes') or ([s['read2']] if s.get('read2') else [])

            out_r1 = clean_fq_dir / f"{unique_s_name}_clean_1.fq.gz"
            out_r2 = clean_fq_dir / f"{unique_s_name}_clean_2.fq.gz"
            html_report = clean_fq_dir / f"{unique_s_name}_fastp.html"
            json_report = clean_fq_dir / f"{unique_s_name}_fastp.json"
            fastp_json_paths.append(str(json_report))

            if step2_done and out_r1.exists() and (not r2_lanes or out_r2.exists()):
                print(f"  {GREEN}✔ [CHECKPOINT] fastp for [{group}] {s_name} already completed. Skipping...{RESET}")
            else:
                # Validate input FASTQ file integrity across all lanes before running fastp
                for fpath in (r1_lanes + r2_lanes):
                    if fpath and not check_gzip_file_integrity(fpath):
                        print(f"  {RED}✘ ERROR: Input FASTQ file '{fpath}' is corrupted or truncated (unexpected EOF).{RESET}")
                        print(f"  {RED}  Please remove '{fpath}' and re-run with a complete FASTQ archive.{RESET}")
                        sys.exit(255)

                temp_concat_files = []
                if len(r1_lanes) > 1:
                    r1_ext = ".fq.gz" if r1_lanes[0].endswith(".gz") else ".fq"
                    merged_r1_in = clean_fq_dir / f"{unique_s_name}_concat_raw_1{r1_ext}"
                    print(f"  Merging {len(r1_lanes)} R1 sequencing lanes for [{group}] {s_name}...")
                    concatenate_lane_files(r1_lanes, merged_r1_in)
                    r1_in_effective = str(merged_r1_in)
                    temp_concat_files.append(merged_r1_in)
                else:
                    r1_in_effective = r1_lanes[0]

                r2_in_effective = ""
                if s['read_type'] == "paired" and r2_lanes:
                    if len(r2_lanes) > 1:
                        r2_ext = ".fq.gz" if r2_lanes[0].endswith(".gz") else ".fq"
                        merged_r2_in = clean_fq_dir / f"{unique_s_name}_concat_raw_2{r2_ext}"
                        print(f"  Merging {len(r2_lanes)} R2 sequencing lanes for [{group}] {s_name}...")
                        concatenate_lane_files(r2_lanes, merged_r2_in)
                        r2_in_effective = str(merged_r2_in)
                        temp_concat_files.append(merged_r2_in)
                    else:
                        r2_in_effective = r2_lanes[0]

                cmd_fastp = [
                    "fastp",
                    "--in1", r1_in_effective,
                    "--out1", str(out_r1),
                    "--thread", str(allocated_threads),
                    "--html", str(html_report),
                    "--json", str(json_report)
                ]
                if s['read_type'] == "paired" and r2_in_effective:
                    cmd_fastp.extend(["--in2", r2_in_effective, "--out2", str(out_r2)])

                print(f"  Running fastp for [{group}] {s_name}...")
                try:
                    run_command_step(cmd_fastp, f"fastp_{unique_s_name}")
                finally:
                    for tmp_f in temp_concat_files:
                        try:
                            if tmp_f.exists():
                                tmp_f.unlink()
                        except OSError:
                            pass

                if not out_r1.exists() or out_r1.stat().st_size == 0:
                    raise RuntimeError(f"Error: fastp failed to generate clean R1 FASTQ for sample '{unique_s_name}'. Output '{out_r1}' is missing or empty.")
                if r2_in_effective and (not out_r2.exists() or out_r2.stat().st_size == 0):
                    raise RuntimeError(f"Error: fastp failed to generate clean R2 FASTQ for paired-end sample '{unique_s_name}'. Output '{out_r2}' is missing or empty.")

            clean_samples.append({
                "group": group,
                "sample_name": s_name,
                "unique_name": unique_s_name,
                "clean_r1": str(out_r1),
                "clean_r2": str(out_r2) if s['read_type'] == "paired" else "",
                "read_type": s['read_type']
            })

        set_checkpoint("step2_fastp", "COMPLETED")

        # Auto-detect post-trimming mean read length right after fastp (used by STAR sjdbOverhang & rMATS)
        auto_read_len = get_mean_read_length_from_fastp(fastp_json_paths)
        sjdb_overhang = max(1, auto_read_len - 1)
        print(f"  {GREEN}✔ Auto-detected Average Post-Trimming Read Length: {auto_read_len} bp (STAR sjdbOverhang={sjdb_overhang}){RESET}")

        # ----------------------------------------------------------------------
        # Step 3: Genome Alignment (STAR 2-pass) with Optimal sjdbOverhang
        # ----------------------------------------------------------------------
        print(f"\n{BOLD}[Step 3/6] Genome Alignment (STAR 2-pass)...{RESET}")
        step3_done = checkpoint.get("step3_alignment", {}).get("status") == "COMPLETED"

        # Check STAR Index
        star_genome_file = star_index_dir / "Genome"
        if not star_genome_file.exists():
            print(f"  {YELLOW}STAR Genome Index not found in {star_index_dir}. Generating index (--sjdbOverhang {sjdb_overhang})...{RESET}")
            star_index_dir.mkdir(parents=True, exist_ok=True)
            cmd_star_idx = [
                "STAR",
                "--runMode", "genomeGenerate",
                "--genomeDir", str(star_index_dir),
                "--genomeFastaFiles", str(fasta_path),
                "--sjdbGTFfile", str(gtf_path),
                "--sjdbOverhang", str(sjdb_overhang),
                "--runThreadN", str(allocated_threads)
            ]
            run_command_step(cmd_star_idx, "STAR_genomeGenerate")

        # Safe decompression command for STAR across Linux and macOS
        import platform
        if shutil.which("gzcat"):
            star_read_cmd = "gzcat"
        elif shutil.which("zcat") and platform.system() != "Darwin":
            star_read_cmd = "zcat"
        else:
            star_read_cmd = "gzip -dc"

        bam_files = {"control": [], "treatment": []}
        for cs in clean_samples:
            s_name = cs['sample_name']
            unique_s_name = cs['unique_name']
            group = cs['group']
            c_r1 = cs['clean_r1']
            c_r2 = cs['clean_r2']
            out_prefix = aligned_bam_dir / f"{unique_s_name}_"
            sorted_bam = aligned_bam_dir / f"{unique_s_name}_Aligned.sortedByCoord.out.bam"

            if step3_done and sorted_bam.exists() and sorted_bam.stat().st_size > 0:
                print(f"  {GREEN}✔ [CHECKPOINT] STAR alignment for [{group}] {s_name} already completed ({sorted_bam.name}). Skipping...{RESET}")
            else:
                reads_arg = [c_r1]
                if c_r2:
                    reads_arg.append(c_r2)

                star_sort_ram = system_settings.get("star_bam_sort_ram_bytes", max(4000000000, int(system_settings.get("total_ram_gb", 32) * 0.75 * 1073741824)))
                cmd_star_align = [
                    "STAR",
                    "--genomeDir", str(star_index_dir),
                    "--readFilesIn", *reads_arg,
                    "--readFilesCommand", star_read_cmd,
                    "--outSAMtype", "BAM", "SortedByCoordinate",
                    "--twopassMode", "Basic",
                    "--outFileNamePrefix", str(out_prefix),
                    "--limitBAMsortRAM", str(star_sort_ram),
                    "--runThreadN", str(allocated_threads)
                ]
                print(f"  Running STAR 2-pass alignment for [{group}] {s_name}...")
                run_command_step(cmd_star_align, f"STAR_align_{unique_s_name}")

                if not sorted_bam.exists() or sorted_bam.stat().st_size == 0:
                    raise RuntimeError(
                        f"Error: STAR alignment failed to generate sorted BAM for sample '{unique_s_name}'. "
                        f"Expected BAM file '{sorted_bam}' was not created or is empty. "
                        f"Please inspect the STAR log file: '{out_prefix}Log.out'."
                    )

            bam_files[group].append(str(sorted_bam))

        set_checkpoint("step3_alignment", "COMPLETED")

        # ----------------------------------------------------------------------
        # Step 4: Expression Quantification & DEG Analysis (PyDESeq2)
        # ----------------------------------------------------------------------
        print(f"\n{BOLD}[Step 4/6] Quantification & Differential Expression (DEG)...{RESET}")
        step4_done = checkpoint.get("step4_deg", {}).get("status") == "COMPLETED"

        counts_matrix_file = deg_dir / "counts_matrix.txt"

        is_paired_experiment = any(cs.get("read_type") == "paired" for cs in clean_samples)
        rmats_read_type = "paired" if is_paired_experiment else "single"
        lib_type = str(inputs_config.get("lib_type", "fr-unstranded")).strip()
        paired_samples_flag = bool(inputs_config.get("paired_samples", False))

        fc_strand_map = {
            "fr-unstranded": "0",
            "fr-secondstrand": "1",
            "fr-firststrand": "2",
        }
        fc_strand = fc_strand_map.get(lib_type.lower(), "0")

        if step4_done and deg_result_csv.exists() and deg_result_csv.stat().st_size > 0:
            print(f"  {GREEN}✔ [CHECKPOINT] DEG result already exists at {deg_result_csv}. Skipping...{RESET}")
        else:
            all_bams = bam_files["control"] + bam_files["treatment"]
            cmd_fc = [
                "featureCounts",
                "-a", str(gtf_path),
                "-o", str(counts_matrix_file),
                "-s", fc_strand,
                "-T", str(allocated_threads)
            ]
            if is_paired_experiment:
                cmd_fc.extend(["-p", "--countReadPairs"])
            cmd_fc.extend(all_bams)

            print(f"  Quantifying gene counts with featureCounts (strand=-s {fc_strand}, paired={is_paired_experiment})...")
            run_command_step(cmd_fc, "featureCounts")

            print("  Calculating Differential Gene Expression (Size Factor Normalization & Dispersion Shrinkage)...")
            from core.deg_calculator import run_deg_analysis
            deg_engine_recorded = run_deg_analysis(
                str(counts_matrix_file),
                bam_files["control"],
                bam_files["treatment"],
                str(deg_result_csv),
                paired_samples=paired_samples_flag
            )

        set_checkpoint("step4_deg", "COMPLETED", {"deg_engine": deg_engine_recorded or "Cached"})

        # ----------------------------------------------------------------------
        # Step 5: Alternative Splicing Quantification (rMATS-turbo)
        # ----------------------------------------------------------------------
        print(f"\n{BOLD}[Step 5/6] Alternative Splicing Quantification (rMATS)...{RESET}")
        step5_done = checkpoint.get("step5_rmats", {}).get("status") == "COMPLETED"

        b1_file = rmats_dir / "b1.txt"
        b2_file = rmats_dir / "b2.txt"

        with open(b1_file, "w") as f1:
            f1.write(",".join(bam_files["control"]))
        with open(b2_file, "w") as f2:
            f2.write(",".join(bam_files["treatment"]))

        novel_ss_enabled = bool(splicing_cfg.get("novel_splice_sites", True))

        if step5_done and any((rmats_dir / f"{e}.MATS.JC.txt").exists() for e in ["SE", "RI", "MXE"]):
            print(f"  {GREEN}✔ [CHECKPOINT] rMATS Alternative Splicing results already exist in {rmats_dir}/. Skipping...{RESET}")
        else:
            tmp_dir = rmats_dir / "tmp"
            if tmp_dir.exists():
                shutil.rmtree(tmp_dir)
            tmp_dir.mkdir(parents=True, exist_ok=True)

            cmd_rmats_prep = [
                "rmats.py",
                "--b1", str(b1_file),
                "--b2", str(b2_file),
                "--gtf", str(gtf_path),
                "-t", rmats_read_type,
                "--readLength", str(auto_read_len),
                "--variable-read-length",
                "--libType", lib_type,
                "--nthread", str(allocated_threads),
                "--od", str(rmats_dir),
                "--tmp", str(tmp_dir),
                "--task", "prep"
            ]
            if novel_ss_enabled:
                cmd_rmats_prep.append("--novelSS")

            print(f"  Running rMATS Prep Stage (threads={allocated_threads}, readType={rmats_read_type}, libType={lib_type}, novelSS={novel_ss_enabled})...")
            run_command_step(cmd_rmats_prep, "rMATS_prep")

            post_threads = min(4, allocated_threads)
            cmd_rmats_post = [
                "rmats.py",
                "--b1", str(b1_file),
                "--b2", str(b2_file),
                "--gtf", str(gtf_path),
                "-t", rmats_read_type,
                "--readLength", str(auto_read_len),
                "--variable-read-length",
                "--libType", lib_type,
                "--nthread", str(post_threads),
                "--od", str(rmats_dir),
                "--tmp", str(tmp_dir),
                "--task", "post"
            ]
            if novel_ss_enabled:
                cmd_rmats_post.append("--novelSS")

            print(f"  Running rMATS Post Stage (Event Counting & Stats) with threads={post_threads}...")

            tool_bin = find_binary("rmats.py")
            if tool_bin and os.path.exists(tool_bin):
                exec_cmd = ([sys.executable, tool_bin] if tool_bin.endswith(".py") else [tool_bin]) + cmd_rmats_post[1:]
                print(f"  {DIM}Executing: {' '.join(exec_cmd)}{RESET}")
                res = subprocess.run(exec_cmd)
                if res.returncode != 0:
                    print(f"  {YELLOW}⚠ Notice: rMATS post-stage failed (return code {res.returncode}). Retrying post-stage with single thread (--nthread 1) to bypass glibc memory corruption...{RESET}")
                    cmd_rmats_post_single = cmd_rmats_post.copy()
                    cmd_rmats_post_single[cmd_rmats_post_single.index("--nthread") + 1] = "1"
                    run_command_step(cmd_rmats_post_single, "rMATS_post_single")
                else:
                    print(f"  {GREEN}✔ Completed rMATS_analysis successfully.{RESET}")
            else:
                run_command_step(cmd_rmats_post, "rMATS_post")

        set_checkpoint("step5_rmats", "COMPLETED", {"novelSS": novel_ss_enabled})
    else:
        print(f"\n{BOLD}[Report-Only Mode] Skipping upstream Steps 1–5 and validating existing outputs...{RESET}")
        has_rmats_tables = rmats_dir.exists() and any(
            (rmats_dir / f"{ev}.MATS.{ct}.txt").exists()
            for ev in ["SE", "RI", "MXE", "A5SS", "A3SS"]
            for ct in ["JC", "JCEC"]
        )
        if not has_rmats_tables:
            print(f"  {RED}✘ ERROR: No rMATS event tables (*.MATS.JC.txt / *.MATS.JCEC.txt) found in '{rmats_dir}'.{RESET}")
            sys.exit(1)
        print(f"  {GREEN}✔ Found existing rMATS tables in {rmats_dir}/{RESET}")
        if deg_result_csv.exists():
            print(f"  {GREEN}✔ Found existing DEG table at {deg_result_csv}{RESET}")

    # --------------------------------------------------------------------------
    # Step 6: Generate Standalone HTML Interactive Report & Provenance Summary
    # --------------------------------------------------------------------------
    print(f"\n{BOLD}[Step 6/6] Generating Standalone Interactive HTML Report & Metrics Summary...{RESET}")
    html_report_path = outputs_base_dir / "gensplice_report.html"
    metrics_json_path = outputs_base_dir / "manuscript_metrics_summary.json"
    provenance_json_path = outputs_base_dir / "pipeline_provenance.json"

    try:
        from core.deg_loader import load_deg_data
        from core.rmats_loader import load_rmats_data, select_primary_splicing_events
        from core.merger import merge_deg_and_rmats
        from visualizer.report_exporter import export_html_report

        min_junc_reads = int(splicing_cfg.get("min_junction_reads", 10))
        dpsi_cutoff = float(splicing_cfg.get("delta_psi_cutoff", 0.10))
        as_fdr_cutoff = float(splicing_cfg.get("fdr_cutoff", 0.05))
        noise_dpsi = float(splicing_cfg.get("noise_delta_psi_cutoff", 0.05))
        rmats_count_type = str(splicing_cfg.get("count_type", "JC")).strip().upper()
        novel_ss_flag = bool(splicing_cfg.get("novel_splice_sites", True))
        ncbi_email_cfg = str(report_cfg.get("ncbi_email", "skt526@gmail.com")).strip()

        df_rmats_all = load_rmats_data(
            str(rmats_dir),
            filter_noise=False,
            min_junction_reads=min_junc_reads,
            noise_delta_psi_cutoff=noise_dpsi,
            count_type=rmats_count_type
        )
        df_rmats_primary = select_primary_splicing_events(df_rmats_all)

        if deg_result_csv.exists() and deg_result_csv.stat().st_size > 0:
            df_deg_raw = load_deg_data(
                str(deg_result_csv),
                gtf_path=str(gtf_path) if gtf_path.exists() else None,
                filter_noise=False
            )
            if not deg_engine_recorded and "stat_engine" in df_deg_raw.columns:
                engs = [str(x) for x in df_deg_raw["stat_engine"].drop_nulls().unique().to_list() if str(x).strip()]
                if engs:
                    deg_engine_recorded = engs[0]
        else:
            df_deg_raw = None

        # 1. Representative event per gene for Volcano plot & KPI cards (gene-level deduplication)
        df_merged_report = merge_deg_and_rmats(
            df_deg_raw,
            df_rmats_primary,
            delta_psi_cutoff=dpsi_cutoff,
            as_fdr_cutoff=as_fdr_cutoff,
            deduplicate_genes=True,
            filter_noise=False,
            noise_delta_psi_cutoff=noise_dpsi
        )
        # 2. Multi-event preserved dataset for Event-Level Isoform table and Sashimi isoforms
        df_merged_all_events = merge_deg_and_rmats(
            df_deg_raw,
            df_rmats_all,
            delta_psi_cutoff=dpsi_cutoff,
            as_fdr_cutoff=as_fdr_cutoff,
            deduplicate_genes=False,
            filter_noise=False,
            noise_delta_psi_cutoff=noise_dpsi
        )

        tool_versions = collect_tool_versions()
        rmats_mode_str = f"rMATS-turbo ({rmats_count_type}{', --novelSS' if novel_ss_enabled_or_cfg(novel_ss_flag) else ''}, ΔPSI = Treatment − Control)"
        pipeline_metadata = {
            "deg_engine": deg_engine_recorded or ("External DEG Table" if df_deg_raw is not None else "None"),
            "rmats_mode": rmats_mode_str,
            "tool_versions": tool_versions,
        }

        with open(provenance_json_path, "w", encoding="utf-8") as pf:
            json.dump(pipeline_metadata, pf, indent=2)

        export_summary_metrics_json(
            df_merged_report=df_merged_report,
            df_merged_all_events=df_merged_all_events,
            output_json_path=metrics_json_path,
            dpsi_cutoff=dpsi_cutoff,
            as_fdr_cutoff=as_fdr_cutoff,
            deg_engine=pipeline_metadata["deg_engine"],
            rmats_mode=rmats_count_type
        )

        export_html_report(
            df_merged=df_merged_report,
            output_html_path=str(html_report_path),
            delta_psi_cutoff=dpsi_cutoff,
            as_fdr_cutoff=as_fdr_cutoff,
            df_all_events=df_merged_all_events,
            fasta_path=str(fasta_path) if fasta_path.exists() else None,
            gtf_path=str(gtf_path) if gtf_path.exists() else None,
            organism=ref_settings.get("organism", "Homo sapiens"),
            ncbi_email=ncbi_email_cfg,
            pipeline_metadata=pipeline_metadata
        )
        set_checkpoint("step6_report", "COMPLETED", {"report_path": str(html_report_path), "metrics_path": str(metrics_json_path)})
        print(f"  {GREEN}✔ Standalone Interactive HTML Report generated: {html_report_path}{RESET}")
        print(f"  {GREEN}✔ Summary Metrics JSON exported: {metrics_json_path}{RESET}")
    except Exception as e:
        print(f"  {RED}✘ ERROR: Failed to generate standalone HTML report: {e}{RESET}")
        sys.exit(1)

    if not args.report_only:
        # ----------------------------------------------------------------------
        # Copy/Archive outputs/ to outputs_{YYMMDD}_{HHMMSS}
        # ----------------------------------------------------------------------
        archive_suffix = datetime.now().strftime("%y%m%d_%H%M%S")
        archive_dir = Path(f"{outputs_base_dir.name}_{archive_suffix}")
        try:
            if outputs_base_dir.exists():
                if archive_dir.exists():
                    shutil.rmtree(archive_dir)
                shutil.copytree(outputs_base_dir, archive_dir, ignore=shutil.ignore_patterns('*_STARtmp', '*.fifo*'))
                print(f"  {GREEN}✔ Archived pipeline output copy to {archive_dir}/ (includes gensplice_report.html){RESET}")
        except Exception as e:
            print(f"  {YELLOW}⚠ Notice: Could not archive outputs directory: {e}{RESET}")

    print(f"\n{CYAN}{BOLD}======================================================================")
    print("           GenSplice-Agent Pipeline Execution Complete! 🎉            ")
    print("======================================================================")
    print(f"{RESET}")
    print(f"Outputs verified:")
    if not args.report_only:
        print(f"  - Cleaned FASTQ:   {clean_fq_dir}/")
        print(f"  - Aligned BAM:     {aligned_bam_dir}/")
    print(f"  - DEG Result:      {deg_result_csv}")
    print(f"  - rMATS Events:    {rmats_dir}/ (SE, RI, A5SS, A3SS, MXE)")
    print(f"  - HTML Report:     {html_report_path}")
    print(f"  - Summary Metrics: {metrics_json_path}")
    print(f"  - Provenance Log:  {provenance_json_path}")
    print(f"\nYou can open your standalone interactive report at: {html_report_path}\n")


def novel_ss_enabled_or_cfg(flag: bool) -> bool:
    return bool(flag)


if __name__ == "__main__":
    main()
