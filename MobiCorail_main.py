#!/usr/bin/env python3
# -*- coding: utf-8 -*-

__author__ = "Jean-Charles Delmas"
__edit__ = "Felix Vandermeeren"
__license__ = "GNU General Public License"
__version__ = "1.3.0"
__email__ = "jean-charles.delmas@chu-montpellier.fr"
__status__ = "prod"

"""
MobiCorail orchestrator.

This script prepares and launches an NF-core/Sarek analysis (mutect2 by default)
with CaptainAchab post-processing.

Sequencer modes:
- NextSeq (legacy default): RUNS_BASE="/mnt/chu-ngs/NEXTSEQ/runs"
  FASTQs under <run_dir>/FastQs with Illumina naming "*_R1_001.fastq.gz"
- AVITI: RUNS_BASE="/mnt/chu-ngs/RUNS/AVITI24/AV253403"
  FASTQs under <run_dir>/FastQs with naming "{sample}_R1.{project}.fastq.gz"

Main steps:
1) Initial checks (directories, templates, environments, FASTQs/BAMs).
2) Generate sample CSV from template.
3) Create Sarek JSON.
4) Run Nextflow Sarek.
5) Switch conda env to gatk4.6Env.
6) Gunzip filtered VCFs.
7) Run CaptainAchab workflows in batches.
8) Filter results via filters.py (AB/TLOD/DEPTH).
9) Optional cleanup.
10) Organize outputs.
11) Move/rsync final directory (if destination pre-existed).

--achabonly allows running CaptainAchab + filters only, starting from an existing
MobiCorail/Sarek directory containing variant_calling/.
"""

import argparse
import gc
import os
import re
import subprocess
import sys
from typing import Optional

# Add scripts/ to import path
SCRIPT_DIR = os.path.join(os.path.dirname(__file__), "scripts")
sys.path.insert(0, SCRIPT_DIR)

from perform_initial_checks import perform_initial_checks
from create_csv_sarek import create_csv_sarek
from create_json_sarek import create_json_sarek
from launch_nextflow_sarek import launch_nextflow_sarek
from switch_env import switch_env
from gunzip_filtered_vcfs import gunzip_filtered_vcfs
from run_captainachab_workflow import run_captainachab_workflow
from organize_achab_outputs import organize_achab_outputs
from cleanup import cleanup
from move_inside_run_dir import move_inside_run_dir


def _to_float_fr(value: str) -> float:
    if isinstance(value, str):
        value = value.replace("\u00A0", "").replace(" ", "").replace(",", ".")
    return float(value)


def parse_allelic_balance(value: str):
    try:
        a, b = value.split(",")
        return _to_float_fr(a), _to_float_fr(b)
    except Exception as exc:
        raise argparse.ArgumentTypeError(
            "Allelic balance must be two numbers separated by a comma (e.g., 0.01,0.39)"
        ) from exc


def error_and_exit(msg: str, code: int = 1) -> None:
    print(f"[ERROR] {msg}", file=sys.stderr)
    raise SystemExit(code)


class LoggerTee:
    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        for s in self.streams:
            s.write(text)

    def flush(self):
        for s in self.streams:
            s.flush()


def _resolve_sequencer(args) -> str:
    # Backward compatible default: NextSeq if neither flag set
    if not args.aviti and not args.nextseq:
        args.nextseq = True
    return "AVITI" if args.aviti else "NEXTSEQ"


def _validate_aviti_run_subdir(run_subdir: str) -> None:
    # Accept YYMMDD_ or YYYYMMDD_ prefix
    if not re.match(r"^\d{6,8}_AV253403", run_subdir):
        error_and_exit(
            "With --aviti, run_subdir must start with <date>_AV253403 "
            "(YYMMDD or YYYYMMDD). Got: " + run_subdir
        )


def _resolve_runs_base(args) -> str:
    if args.sequencer_runs:
        if not os.path.isabs(args.sequencer_runs):
            error_and_exit("--sequencer_runs must be an absolute path.")
        if not os.path.isdir(args.sequencer_runs):
            error_and_exit(f"--sequencer_runs directory does not exist: {args.sequencer_runs}")
        return args.sequencer_runs

    if args.sequencer == "AVITI":
        return "/mnt/chu-ngs/RUNS/AVITI24/AV253403"
    return "/mnt/chu-ngs/NEXTSEQ/runs"


def main() -> None:
    if any(a in ("--version", "-V") for a in sys.argv[1:]):
        print(__version__)
        raise SystemExit(0)

    parser = argparse.ArgumentParser(description="Orchestrate the MobiCorail pipeline")

    parser.add_argument(
        "run_subdir",
        help=(
            "Run subdirectory name.\n"
            "- NextSeq example: 250102_NBXXXXXX_0000_XXXXXXXXXX\n"
            "- AVITI example:   20260212_AV253403_XXXX (prefix date_AV253403...)"
        ),
    )
    parser.add_argument("run_id", help="Run identifier (e.g. 250102_UMAI_hg19).")

    parser.add_argument("--status", default="1", help="Value for status field.")
    parser.add_argument("--cleanup", action="store_true", help="Perform cleanup after Sarek run.")
    parser.add_argument("--bam_dir", help="Start at variant calling step, should be a directory in absolute path.")
    parser.add_argument("--hg38", action="store_true", help="Use pathways for HG38 analysis.")
    parser.add_argument("--samples", help="Comma-separated list of samples to restrict analysis to (e.g. CSG1234,CAD6789).")
    parser.add_argument("--caller", help="Comma-separated list of variant callers from Sarek to use (e.g. haplotypecaller,deepvariant). Default: mutect2.")
    parser.add_argument("--bed", help="Absolute path for BED file to use as intervals in Sarek JSON for analysis.")
    parser.add_argument("--genomeref", help="Absolute path for genome reference to use for analysis (must be FASTA).")
    parser.add_argument("--sarekonly", action="store_true", help="Only use Sarek and exit the pipeline (no CaptainAchab).")
    parser.add_argument("--achabonly", metavar="MOSAIC_DIR", help="Run only CaptainAchab + downstream filters from an existing MobiCorail/Sarek directory (must contain variant_calling/).")
    parser.add_argument("--pathout", help="Absolute path to the central base work directory where all pipeline outputs will be created.")
    parser.add_argument("--sequencer_runs", help="Absolute path to the base directory containing runs (override RUNS_BASE).")

    seq_group = parser.add_mutually_exclusive_group()
    seq_group.add_argument("--nextseq", action="store_true", help="Use NextSeq run structure (default if no mode specified).")
    seq_group.add_argument("--aviti", action="store_true", help='Use AVITI run structure (RUNS_BASE="/mnt/chu-ngs/RUNS/AVITI24/AV253403").')

    parser.add_argument("--allelicbalance", type=parse_allelic_balance, default=parse_allelic_balance("0.01,0.39"),
                        help="Allelic balance filter range as two floats separated by a comma (default: 0.01,0.39).")
    parser.add_argument("--tlod", default="15,00", help="Minimum TLOD threshold for filtering CaptainAchab step. Default: 15,00")
    parser.add_argument("--depth", default=30, type=int, help="Minimum Case Depth threshold for filtering CaptainAchab step. Default: 30")
    parser.add_argument("--outdir", help="Absolute path where the final MobiCorail directory will be rsynced. If not set, defaults to the run directory (only if it pre-existed).")
    parser.add_argument("--umi", action="store_true", help="Load a specific template in HG38 for UMI structures.")
    parser.add_argument("-c", "--config", help="Absolute path to your config file for Sarek.")
    parser.add_argument("--version", action="version", version=__version__, help="Print MobiCorail version and exit.")
    args = parser.parse_args()

    # Sequencer normalization (uniform)
    args.sequencer = _resolve_sequencer(args)
    if args.sequencer == "AVITI":
        _validate_aviti_run_subdir(args.run_subdir)

    is_achab_only = args.achabonly is not None
    if is_achab_only and args.sarekonly:
        error_and_exit("Options --sarekonly and --achabonly are mutually exclusive.")

    # Resolve run directory
    runs_base = _resolve_runs_base(args)
    run_dir = os.path.join(runs_base, args.run_subdir)

    run_dir_preexisted = os.path.isdir(run_dir)
    os.makedirs(run_dir, exist_ok=True)  # for logs (do not infer pre-existence from this)

    # Rsync destination rules
    if args.outdir:
        if not os.path.isabs(args.outdir):
            error_and_exit("--outdir must be an absolute path.")
        dest_for_rsync: Optional[str] = args.outdir if os.path.isdir(args.outdir) else None
    else:
        dest_for_rsync = run_dir if run_dir_preexisted else None

    # Setup logging
    log_path = os.path.join(run_dir, f"{args.run_id}_MobiCorail.log")
    log_f = open(log_path, "w", encoding="utf-8")

    sys.stdout = LoggerTee(sys.__stdout__, log_f)
    sys.stderr = LoggerTee(sys.__stderr__, log_f)

    try:
        # Constants and templates
        template_csv = "/bioinfo/softs/MobiCorail/templates/Template-Sarek-Mosaique-CSV-V1_input.csv"
        template_json_sarek = "/bioinfo/softs/MobiCorail/templates/Template-Sarek-Mosaique-PARAMS-V2_inputs.json"
        template_json_sarek_hg38 = "/bioinfo/softs/MobiCorail/templates/Template-Sarek-Mosaique-PARAMS-V2-HG38_inputs.json"
        template_json_sarek_umi = "/bioinfo/softs/MobiCorail/templates/Template-Sarek-Mosaique-PARAMS-V2_UMI_inputs.json"
        template_json_achab = "/bioinfo/softs/MobiCorail/templates/Template-Sarek-Mosaique-CAPTAINACHAB-V1_inputs.json"
        template_json_achab_hg38 = "/bioinfo/softs/MobiCorail/templates/Template-Sarek-Mosaique-CAPTAINACHAB-V1-HG38_inputs.json"

        conda_sh = "/bioinfo/softs/miniconda3/etc/profile.d/conda.sh"
        conda_env_nf = "/bioinfo/conda_envs/NFEnv"
        conda_env_gatk = "/bioinfo/conda_envs/gatk4.6Env"

        # Initial checks / mosaic_dir resolution
        if is_achab_only:
            if not os.path.isabs(args.achabonly):
                error_and_exit("--achabonly must be an absolute path.")
            if not os.path.isdir(args.achabonly):
                error_and_exit(f"--achabonly directory does not exist: {args.achabonly}")

            mosaic_dir = os.path.abspath(args.achabonly)
            fastq_dir = None
            samples = {}
            print(f"✔ CaptainAchab-only mode activated. Existing run directory: {mosaic_dir}")
        else:
            fastq_dir, samples, mosaic_dir = perform_initial_checks(
                run_dir=run_dir,
                template_csv=template_csv,
                template_json_sarek=template_json_sarek,
                template_json_sarek_hg38=template_json_sarek_hg38,
                template_json_sarek_umi=template_json_sarek_umi,
                template_json_captainachab=template_json_achab,
                template_json_captainachab_hg38=template_json_achab_hg38,
                conda_sh=conda_sh,
                conda_env_nf=conda_env_nf,
                conda_env_gatk=conda_env_gatk,
                run_id=args.run_id,
                args=args,
                version_str=__version__,
            )

        # Restrict samples if requested (only when Sarek is in play)
        if not is_achab_only and args.samples:
            wanted = [s.strip() for s in args.samples.split(",") if s.strip()]
            missing = [s for s in wanted if s not in samples]
            if missing:
                error_and_exit(
                    "Sample(s) not found in FastQs directory: "
                    + ", ".join(missing)
                    + "\nSamples found: "
                    + ", ".join(samples.keys())
                )
            samples = {s: info for s, info in samples.items() if s in wanted}
            print(f"✔ Restrict analysis to these samples: {', '.join(samples.keys())}")

        # Create CSV/JSON and run Sarek (unless achab-only)
        if not is_achab_only:
            out_csv = create_csv_sarek(samples, mosaic_dir, args, template_csv)
            json_path = create_json_sarek(
                mosaic_dir,
                args,
                template_json_sarek,
                template_json_sarek_hg38,
                out_csv,
                error_and_exit,
            )
            launch_nextflow_sarek(mosaic_dir, json_path, conda_sh, conda_env_nf, args)

        # Post-processing of Sarek VCFs (gunzip) only if Sarek ran and we continue
        if not is_achab_only and not args.sarekonly:
            switch_env(conda_sh, conda_env_gatk)
            gunzip_filtered_vcfs(mosaic_dir, samples, error_and_exit, callers=args.caller)

        # Run CaptainAchab workflow (normal and achab-only)
        achab_samples = None
        if not args.sarekonly:
            achab_samples = run_captainachab_workflow(
                mosaic_dir,
                args,
                template_json_achab,
                template_json_achab_hg38,
                conda_sh,
                conda_env_gatk,
                error_and_exit,
                callers=args.caller,
            )

        # Cleanup (never in achab-only)
        if args.cleanup and not is_achab_only:
            cleanup(mosaic_dir, samples.keys(), callers=args.caller)

        # Organize + filters
        if not args.sarekonly:
            if not achab_samples:
                error_and_exit("No CaptainAchab samples detected; cannot organize outputs.")

            organize_achab_outputs(mosaic_dir, achab_samples.keys())

            min_ab, max_ab = args.allelicbalance if args.allelicbalance else (0.01, 0.39)

            filter_script_path = os.path.join(SCRIPT_DIR, "filters.py")
            achab_dir = os.path.join(mosaic_dir, "achab")
            filter_cmd = (
                f". {conda_sh} && conda activate {conda_env_gatk} && "
                f"python {filter_script_path} {achab_dir} {min_ab} {max_ab} "
                f"--tlod {args.tlod} --depth {args.depth}"
            )
            subprocess.run(filter_cmd, shell=True, executable="/bin/bash", check=True)

        # Rsync/move into destination base only if it pre-existed
        if not is_achab_only:
            if dest_for_rsync and os.access(dest_for_rsync, os.W_OK):
                move_inside_run_dir(dest_for_rsync, mosaic_dir, require_existing=True)
            else:
                print("✘ Rsync skipped: destination missing or did not pre-exist.")
        else:
            print("ℹ CaptainAchab-only mode: final rsync skipped.")

        print("✔ Bioinformatics analysis completed!")
        raise SystemExit(0)

    except SystemExit:
        raise
    except Exception as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        raise SystemExit(1)
    finally:
        sys.stdout = sys.__stdout__
        sys.stderr = sys.__stderr__
        try:
            if not log_f.closed:
                log_f.flush()
                log_f.close()
        finally:
            gc.collect()


if __name__ == "__main__":
    main()
