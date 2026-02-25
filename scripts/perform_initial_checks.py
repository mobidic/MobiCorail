# -*- coding: utf-8 -*-

import glob
import json
import os
import sys
import time
from typing import Dict, List, Tuple


def error_and_exit(msg: str, code: int = 1) -> None:
    print(f"[ERROR] {msg}", file=sys.stderr)
    raise SystemExit(code)


def _print_banner(version_str: str) -> None:
    print(f"\n============= MOBICORAIL PIPELINE VERSION : {version_str} =============\n")
    try:
        project_root = os.path.dirname(os.path.dirname(__file__))
        banner_path = os.path.join(project_root, "MobiCorail_print.txt")
        with open(banner_path, "r", encoding="utf-8") as bf:
            print(bf.read(), end="")
        time.sleep(10)
    except FileNotFoundError:
        pass


def _load_and_validate_json(path: str, label: str) -> None:
    if not os.path.isfile(path):
        error_and_exit(f"{label} not found: {path}")
    print(f"✔ {label} found: {path}")
    try:
        with open(path, "r", encoding="utf-8") as jf:
            json.load(jf)
        print(f"✔ {label} is valid JSON.")
    except json.JSONDecodeError as exc:
        error_and_exit(f"{label} JSON syntax error: {exc}")


def _is_excluded_sample(sample: str) -> bool:
    """
    Exclude control samples (case-insensitive).

    Covers common patterns:
      - exact match: H2O / Eau / PhiX / Undetermined
      - prefix match: H2O_*, Eau_*, PhiX_*, Undetermined_*
    """
    excluded = {"h2o", "eau", "phix", "undetermined"}
    s = (sample or "").strip().lower()
    return s in excluded or any(s.startswith(x) for x in excluded)


def _find_fastqs(fastq_dir: str, sequencer: str) -> Tuple[List[str], List[str]]:
    if sequencer == "AVITI":
        r1_files = glob.glob(os.path.join(fastq_dir, "*_R1.*.fastq.gz"))
        r2_files = glob.glob(os.path.join(fastq_dir, "*_R2.*.fastq.gz"))
        print(f"✔ [AVITI] Found {len(r1_files)} R1 files and {len(r2_files)} R2 files")
        return r1_files, r2_files

    # NEXTSEQ
    r1_files = glob.glob(os.path.join(fastq_dir, "*_R1_001.fastq.gz"))
    r2_files = glob.glob(os.path.join(fastq_dir, "*_R2_001.fastq.gz"))
    print(f"✔ [NextSeq] Found {len(r1_files)} R1 files and {len(r2_files)} R2 files")
    return r1_files, r2_files


def _extract_sample_from_fastq_name(filename: str, read: str, sequencer: str) -> str:
    """
    Returns the sample key from a FASTQ basename.

    NEXTSEQ:
        <sample>_S1_L001_R1_001.fastq.gz  => sample = <sample> (split at first "_S")
    AVITI:
        <sample>_R1.<project>.fastq.gz    => sample = <sample> (split at "_R1.")
    """
    base = os.path.basename(filename)
    if base.startswith("Undetermined_"):
        return ""

    if sequencer == "AVITI":
        token = f"_{read}."
        if token not in base:
            return ""
        return base.split(token, 1)[0]

    # NEXTSEQ
    return base.split("_S", 1)[0]


def _pair_fastqs(r1_files: List[str], r2_files: List[str], sequencer: str) -> Dict[str, Dict[str, str]]:
    samples: Dict[str, Dict[str, str]] = {}

    seen_r1 = set()
    seen_r2 = set()

    # R1
    for fq in r1_files:
        base = os.path.basename(fq)
        if base in seen_r1:
            continue
        seen_r1.add(base)

        sample = _extract_sample_from_fastq_name(fq, "R1", sequencer)
        if not sample or _is_excluded_sample(sample):
            continue

        samples.setdefault(sample, {})
        if "R1" in samples[sample] and samples[sample]["R1"] != fq:
            error_and_exit(
                f"Multiple R1 FASTQs detected for sample '{sample}' (collision).\n"
                f"Example: {samples[sample]['R1']} AND {fq}"
            )
        samples[sample]["R1"] = fq

    # R2
    for fq in r2_files:
        base = os.path.basename(fq)
        if base in seen_r2:
            continue
        seen_r2.add(base)

        sample = _extract_sample_from_fastq_name(fq, "R2", sequencer)
        if not sample or _is_excluded_sample(sample):
            continue

        samples.setdefault(sample, {})
        if "R2" in samples[sample] and samples[sample]["R2"] != fq:
            error_and_exit(
                f"Multiple R2 FASTQs detected for sample '{sample}' (collision).\n"
                f"Example: {samples[sample]['R2']} AND {fq}"
            )
        samples[sample]["R2"] = fq

    # Completeness check
    incomplete = []
    for s, info in samples.items():
        missing = []
        if "R1" not in info:
            missing.append("R1")
        if "R2" not in info:
            missing.append("R2")
        if missing:
            incomplete.append((s, missing))

    if incomplete:
        for s, miss in incomplete:
            print(f"[ERROR] Sample {s} incomplete, missing: {', '.join(miss)}", file=sys.stderr)
        error_and_exit("Aborting due to incomplete FASTQ pairs.")

    print(f"✔ All FASTQ pairs complete: {len(samples)} samples (excluding Undetermined/H2O/Eau/PhiX).")
    return samples


def _scan_bams(bam_dir: str) -> Dict[str, Dict[str, str]]:
    """
    Build a sample map from a BAM/CRAM directory and validate presence of indexes.
    Filters out controls: H2O / Eau / PhiX / Undetermined (case-insensitive, prefix-aware).
    """
    samples: Dict[str, Dict[str, str]] = {}

    bam_files = glob.glob(os.path.join(bam_dir, "*.bam"))
    cram_files = glob.glob(os.path.join(bam_dir, "*.cram"))

    if not bam_files and not cram_files:
        error_and_exit("No BAM/CRAM found in --bam_dir.")

    # BAM
    for bam in bam_files:
        sample = os.path.basename(bam).split(".")[0]
        if _is_excluded_sample(sample):
            continue

        bai1 = bam + ".bai"
        bai2 = os.path.join(bam_dir, f"{sample}.bai")
        bai = bai1 if os.path.isfile(bai1) else (bai2 if os.path.isfile(bai2) else "")
        if not bai:
            error_and_exit(f"Missing BAI index for BAM: {bam}")
        samples[sample] = {"bam": bam, "bai": bai}

    # CRAM
    for cram in cram_files:
        sample = os.path.basename(cram).split(".")[0]
        if _is_excluded_sample(sample):
            continue

        crai1 = cram + ".crai"
        crai2 = os.path.join(bam_dir, f"{sample}.crai")
        crai = crai1 if os.path.isfile(crai1) else (crai2 if os.path.isfile(crai2) else "")
        if not crai:
            error_and_exit(f"Missing CRAI index for CRAM: {cram}")
        samples[sample] = {"cram": cram, "crai": crai}

    print(f"✔ {len(samples)} samples detected from BAM/CRAM (+ indexes), excluding controls.")
    return samples


def perform_initial_checks(
    run_dir,
    template_csv,
    template_json_sarek,
    template_json_sarek_hg38,
    template_json_sarek_umi,
    template_json_captainachab,
    template_json_captainachab_hg38,
    conda_sh,
    conda_env_nf,
    conda_env_gatk,
    run_id,
    args,
    version_str="unknown",
):
    _print_banner(version_str)
    print("\n\n=== Starting initial checks ===")

    # Run dir exists
    if not os.path.isdir(run_dir):
        error_and_exit(f"Run directory not found: {run_dir}")
    print(f"✔ Run directory found: {run_dir}")

    sequencer = getattr(args, "sequencer", None) or ("AVITI" if getattr(args, "avitii", False) else "NEXTSEQ")

    # Template CSV
    if not os.path.isfile(template_csv):
        error_and_exit(f"Template CSV for Sarek not found: {template_csv}")
    print(f"✔ Template CSV for Sarek found: {template_csv}")

    # Sarek template selection
    if getattr(args, "umi", False):
        _load_and_validate_json(template_json_sarek_umi, "Sarek Template JSON UMI")
    elif getattr(args, "hg38", False):
        _load_and_validate_json(template_json_sarek_hg38, "Sarek Template JSON HG38")
    else:
        _load_and_validate_json(template_json_sarek, "Sarek Template JSON")

    # CaptainAchab template selection
    if getattr(args, "hg38", False) or getattr(args, "umi", False):
        _load_and_validate_json(template_json_captainachab_hg38, "CaptainAchab Template JSON HG38")
    else:
        _load_and_validate_json(template_json_captainachab, "CaptainAchab Template JSON")

    # Conda assets
    if not os.path.isfile(conda_sh):
        error_and_exit(f"Conda activation script not found: {conda_sh}")
    print(f"✔ Conda activation script found: {conda_sh}")

    if not os.path.isdir(conda_env_nf):
        error_and_exit(f"Conda environment NF-core not found: {conda_env_nf}")
    print(f"✔ Conda environment NF-core found: {conda_env_nf}")

    if not os.path.isdir(conda_env_gatk):
        error_and_exit(f"Conda environment gatk4.6Env not found: {conda_env_gatk}")
    print(f"✔ Conda environment gatk4.6Env found: {conda_env_gatk}")

    # Inputs: FASTQs or BAMs
    fastq_dir = None
    samples = {}

    if getattr(args, "bam_dir", None):
        bam_dir = args.bam_dir
        if not os.path.isabs(bam_dir):
            error_and_exit("--bam_dir must be an absolute path.")
        if not os.path.isdir(bam_dir):
            error_and_exit(f"BAM/CRAM directory not found: {bam_dir}")
        print(f"✔ BAM/CRAM directory found: {bam_dir}")

        samples = _scan_bams(bam_dir)

    else:
        fastq_dir = os.path.join(run_dir, "FastQs")
        if not os.path.isdir(fastq_dir):
            error_and_exit(f"FastQs directory not found: {fastq_dir}")
        print(f"✔ FastQs directory found: {fastq_dir}")

        r1_files, r2_files = _find_fastqs(fastq_dir, sequencer)
        if len(r1_files) == 0 and len(r2_files) == 0:
            error_and_exit(f"No FASTQs detected in {fastq_dir} for sequencer={sequencer}")

        samples = _pair_fastqs(r1_files, r2_files, sequencer)

    if not samples:
        error_and_exit("No samples detected after filtering controls (Undetermined/H2O/Eau/PhiX).")

    # Nextflow config (optional)
    cfg = getattr(args, "config", None)
    if cfg:
        if not os.path.isabs(cfg):
            error_and_exit("--config must be an absolute path.")
        if not os.path.isfile(cfg):
            error_and_exit(f"Nextflow config file not found: {cfg}")
        print(f"✔ Nextflow config: {cfg}")

    # Workspace under central directory
    pathout = getattr(args, "pathout", None)
    if pathout:
        if not os.path.isabs(pathout):
            error_and_exit("--pathout must be an absolute path.")
        if not os.path.isdir(pathout):
            error_and_exit(f"--pathout directory doesn't exist: {pathout}")
        central_base = pathout
    else:
        central_base = "/scratch/tmp/"

    mosaic_dir = os.path.join(central_base, f"MobiCorail_{run_id}")
    try:
        os.makedirs(mosaic_dir, exist_ok=True)
        print(f"✔ Mosaic directory created or exists: {mosaic_dir}")
    except Exception as exc:
        error_and_exit(f"Failed to create output directory {mosaic_dir}: {exc}")

    # Symlink FASTQs (only when FASTQ mode)
    if fastq_dir:
        fastq_symlink_dir = os.path.join(mosaic_dir, "fastqs_symlink")
        try:
            os.makedirs(fastq_symlink_dir, exist_ok=True)
            print(f"✔ Created fastqs_symlink dir: {fastq_symlink_dir}")

            n_links = 0
            for fq in glob.glob(os.path.join(fastq_dir, "*.fastq.gz")):
                link_name = os.path.join(fastq_symlink_dir, os.path.basename(fq))
                if not os.path.islink(link_name):
                    os.symlink(fq, link_name)
                n_links += 1

            print(f"✔ Linked {n_links} FASTQ files into fastqs_symlink")
        except Exception as exc:
            error_and_exit(f"Failed to create FASTQ symlinks: {exc}")

    print("=== Initial checks completed ===")
    return fastq_dir, samples, mosaic_dir
