import os
import re
from pathlib import Path
from typing import List, Dict, Any

FASTQ_EXTENSIONS = ('.fastq', '.fastq.gz', '.fq', '.fq.gz')

# Base names ending with replicate/sample words (e.g., ctrl_rep_1.fq.gz, ctrl_rep_2.fq.gz)
# indicate numbered single-end biological replicates rather than paired-end R1/R2 mates.
_REPLICATE_BASE_RE = re.compile(
    r'(?:^|[_.-])(?:rep|replicate|biol|donor|patient|subj|subject|sample|ctrl|control|treat|treatment|wt|ko|mut)$',
    re.IGNORECASE,
)


def _strip_illumina_lane(base_name: str):
    """
    Splits an Illumina biological sample base from a trailing lane token (_L001, _L002, ...).
    Returns: (biological_base, lane_id_or_None)
    """
    m_lane = re.match(r'^(?P<bio>.+?)_(?P<lane>L\d{3})$', base_name, re.IGNORECASE)
    if m_lane:
        return m_lane.group('bio'), m_lane.group('lane').upper()
    return base_name, None


def get_sample_key_and_read(filename: str):
    """
    Extracts biological sample base name and read indicator ('R1' or 'R2') from filename.
    Automatically normalizes Illumina segment suffixes (_001) and multi-lane tokens (_L001, _L002)
    onto the biological sample key to prevent technical-lane pseudoreplication.
    Returns: (sample_base, read_number) or (None, None)
    """
    parsed = _parse_fastq_filename(filename)
    return parsed["sample_base"], parsed["read"]


def _parse_fastq_filename(filename: str) -> Dict[str, Any]:
    """
    Detailed parser returning sample_base, read ('R1'/'R2'/None), lane ('L001'/None),
    and pattern_kind ('explicit_R', 'numeric_mate', or 'single').
    """
    # Pattern 1: Illumina style <Sample>_L001_R1_001.fastq.gz or <Sample>_R1_001.fastq.gz
    m1 = re.search(
        r'^(?P<base>.+?)_R(?P<read>[12])_(?P<seg>\d{3})\.(?:fastq|fq)(?:\.gz)?$',
        filename,
        re.IGNORECASE,
    )
    if m1:
        bio_base, lane = _strip_illumina_lane(m1.group('base'))
        return {
            "sample_base": bio_base,
            "read": f"R{m1.group('read')}",
            "lane": lane,
            "pattern_kind": "explicit_R",
        }

    # Pattern 2: Standard _R1.fastq.gz / _R2.fastq.gz or _R1_*.fastq.gz / _R2_*.fastq.gz
    m2 = re.search(
        r'^(?P<base>.+?)_R(?P<read>[12])(?:_.*)?\.(?:fastq|fq)(?:\.gz)?$',
        filename,
        re.IGNORECASE,
    )
    if m2:
        bio_base, lane = _strip_illumina_lane(m2.group('base'))
        return {
            "sample_base": bio_base,
            "read": f"R{m2.group('read')}",
            "lane": lane,
            "pattern_kind": "explicit_R",
        }

    # Pattern 3: SRA / ENA style _1.fq.gz / _2.fq.gz (potentially ambiguous with single-end rep_1 / rep_2)
    m3 = re.search(
        r'^(?P<base>.+?)_(?P<read>[12])\.(?:fastq|fq)(?:\.gz)?$',
        filename,
        re.IGNORECASE,
    )
    if m3:
        bio_base, lane = _strip_illumina_lane(m3.group('base'))
        return {
            "sample_base": bio_base,
            "read": f"R{m3.group('read')}",
            "lane": lane,
            "pattern_kind": "numeric_mate",
        }

    raw_stem = re.sub(r'\.(?:fastq|fq)(?:\.gz)?$', '', filename, flags=re.IGNORECASE)
    bio_base, lane = _strip_illumina_lane(raw_stem)
    return {
        "sample_base": bio_base,
        "read": None,
        "lane": lane,
        "pattern_kind": "single",
    }


def detect_fastq_samples_in_dir(
    directory_path: str,
    group_name: str,
    read_type_override: str = "auto",
) -> List[Dict[str, Any]]:
    """
    Scans a directory for FASTQ files, merges multi-lane splits (_L001/_L002) per biological replicate,
    and disambiguates Paired-End (_1/_2) from numbered Single-End biological replicates (rep_1, rep_2, rep_3).
    """
    dir_path = Path(directory_path)
    if not dir_path.exists() or not dir_path.is_dir():
        return []

    files = sorted([f for f in dir_path.iterdir() if f.is_file() and f.name.endswith(FASTQ_EXTENSIONS)])
    if not files:
        return []

    mode = (read_type_override or "auto").strip().lower()

    # Detect bases that also have _3, _4, ... in the same directory (proving _1, _2 are replicate indices, not mates)
    higher_rep_bases = set()
    for f in files:
        m_high = re.search(r'^(?P<base>.+?)_(?P<idx>[3-9]|\d{2,})\.(?:fastq|fq)(?:\.gz)?$', f.name, re.IGNORECASE)
        if m_high:
            bio_base, _ = _strip_illumina_lane(m_high.group('base'))
            higher_rep_bases.add(bio_base)

    r1_lanes_map: Dict[str, List[Path]] = {}
    r2_lanes_map: Dict[str, List[Path]] = {}
    single_lanes_map: Dict[str, List[Path]] = {}

    for file in files:
        if mode == "single":
            raw_stem = re.sub(r'\.(?:fastq|fq)(?:\.gz)?$', '', file.name, flags=re.IGNORECASE)
            bio_base, _ = _strip_illumina_lane(raw_stem)
            single_lanes_map.setdefault(bio_base, []).append(file)
            continue

        info = _parse_fastq_filename(file.name)
        s_base = info["sample_base"]
        read_num = info["read"]
        p_kind = info["pattern_kind"]

        # Disambiguate bare _1 / _2 when they represent Single-End biological replicates
        if p_kind == "numeric_mate" and mode == "auto":
            if s_base in higher_rep_bases or _REPLICATE_BASE_RE.search(s_base):
                raw_stem = re.sub(r'\.(?:fastq|fq)(?:\.gz)?$', '', file.name, flags=re.IGNORECASE)
                bio_base, _ = _strip_illumina_lane(raw_stem)
                single_lanes_map.setdefault(bio_base, []).append(file)
                continue

        if s_base and read_num == "R1":
            r1_lanes_map.setdefault(s_base, []).append(file)
        elif s_base and read_num == "R2":
            r2_lanes_map.setdefault(s_base, []).append(file)
        else:
            single_lanes_map.setdefault(s_base, []).append(file)

    samples = []
    all_paired_bases = sorted(set(list(r1_lanes_map.keys()) + list(r2_lanes_map.keys())))

    for sample_base in all_paired_bases:
        r1_list = sorted(r1_lanes_map.get(sample_base, []))
        r2_list = sorted(r2_lanes_map.get(sample_base, []))

        if r1_list and r2_list:
            if len(r1_list) != len(r2_list):
                read_type = "paired"
                status = "unpaired_lane_mismatch"
            else:
                read_type = "paired"
                status = "paired"
        elif r1_list:
            read_type = "single"
            status = "unpaired_r1_only"
        else:
            read_type = "single"
            status = "unpaired_r2_only"

        r1_primary = r1_list[0] if r1_list else None
        r2_primary = r2_list[0] if r2_list else None

        samples.append({
            "group": group_name,
            "sample_name": sample_base,
            "read1": str(r1_primary) if r1_primary else "",
            "read1_filename": r1_primary.name if r1_primary else "",
            "read1_lanes": [str(p) for p in r1_list],
            "read2": str(r2_primary) if r2_primary else "",
            "read2_filename": r2_primary.name if r2_primary else "",
            "read2_lanes": [str(p) for p in r2_list],
            "lane_count": max(len(r1_list), len(r2_list)),
            "read_type": read_type,
            "status": status,
        })

    for sample_base in sorted(single_lanes_map.keys()):
        s_list = sorted(single_lanes_map[sample_base])
        s_primary = s_list[0]
        samples.append({
            "group": group_name,
            "sample_name": sample_base,
            "read1": str(s_primary),
            "read1_filename": s_primary.name,
            "read1_lanes": [str(p) for p in s_list],
            "read2": "",
            "read2_filename": "",
            "read2_lanes": [],
            "lane_count": len(s_list),
            "read_type": "single",
            "status": "single_end",
        })

    return samples


def scan_all_inputs(inputs_base_dir: str = "./inputs", read_type_override: str = "auto") -> Dict[str, Any]:
    """
    Scans inputs/control and inputs/treatment directories.
    Returns structured results and summary counts.
    """
    control_dir = os.path.join(inputs_base_dir, "control")
    treatment_dir = os.path.join(inputs_base_dir, "treatment")

    control_samples = detect_fastq_samples_in_dir(control_dir, "control", read_type_override=read_type_override)
    treatment_samples = detect_fastq_samples_in_dir(treatment_dir, "treatment", read_type_override=read_type_override)

    all_samples = control_samples + treatment_samples

    total_samples = len(all_samples)
    paired_samples = sum(1 for s in all_samples if s["read_type"] == "paired")
    multi_lane_samples = sum(1 for s in all_samples if s.get("lane_count", 1) > 1)

    return {
        "control_samples": control_samples,
        "treatment_samples": treatment_samples,
        "all_samples": all_samples,
        "summary": {
            "total_samples": total_samples,
            "control_count": len(control_samples),
            "treatment_count": len(treatment_samples),
            "paired_count": paired_samples,
            "single_count": total_samples - paired_samples,
            "multi_lane_count": multi_lane_samples,
        },
    }
