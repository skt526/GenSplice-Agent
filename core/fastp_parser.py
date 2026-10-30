import os
import json
from typing import List

def get_mean_read_length_from_fastp(fastp_json_paths: List[str]) -> int:
    """
    Parses fastp.json report files and calculates the overall average read length.
    Returns integer read length (e.g., 150, 100, 75, 50).
    Defaults to 150 if JSON reports are missing.
    """
    lengths = []
    
    for json_path in fastp_json_paths:
        if os.path.exists(json_path):
            try:
                with open(json_path, 'r', encoding='utf-8') as f:
                    data = json.load(f)
                
                # Prefer post-trimming read length (after_filtering) since STAR/rMATS process trimmed reads;
                # fall back to before_filtering only if after_filtering is absent.
                summary_root = data.get("summary", {})
                summary = summary_root.get("after_filtering") or summary_root.get("before_filtering") or {}
                r1_len = summary.get("read1_mean_length")
                r2_len = summary.get("read2_mean_length")
                if not r1_len and not r2_len:
                    fallback_summary = summary_root.get("before_filtering", {})
                    r1_len = fallback_summary.get("read1_mean_length")
                    r2_len = fallback_summary.get("read2_mean_length")

                if r1_len:
                    lengths.append(float(r1_len))
                if r2_len:
                    lengths.append(float(r2_len))
            except Exception:
                pass

    if lengths:
        avg_len = sum(lengths) / len(lengths)
        return int(round(avg_len))
    
    return 150
