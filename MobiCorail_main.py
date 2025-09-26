#!/usr/bin/env python3

__author__ = 'Jean-Charles Delmas'
__edit__ = 'Felix Vandermeeren'
__license__ = 'GNU General Public License'
__version__ = '1.2.0'
__email__ = 'jean-charles.delmas@chu-montpellier.fr'
__status__ = 'prod'

"""
Script overview:
This script prepares and launches a Sarek NF-core analysis (mutect2 by default) with CaptainAchab post-processing.

Main steps:
1. Perform initial checks (directories, templates, environments, FASTQs).
2. Generate the sample CSV from the template.
3. Create the main JSON for the Sarek pipeline.
4. Run Nextflow Sarek pipeline.
5. Switch Conda environment to gatk4.6Env.
6. Gunzip filtered VCFs.
7. Prepare and launch CaptainAchab workflows in batches of 12.
8. Create a copy of "newHope" CaptainAchab's file and filter it.
9. Optional cleanup of intermediate files.
10. Organize the outputs.
11. Move the repository into the directory run (prompted in first argument by the user).
"""

###################################################################################
##################################### M A I N #####################################
###################################################################################

import os
import sys
import argparse
import subprocess
import gc

# Add the scripts/ directory to the import path
SCRIPT_DIR = os.path.join(os.path.dirname(__file__), "scripts")
sys.path.insert(0, SCRIPT_DIR)

# Import functions from sub-scripts
from perform_initial_checks import perform_initial_checks
from create_csv_sarek import create_csv_sarek
from create_json_sarek import create_json_sarek
from launch_nextflow_sarek import launch_nextflow_sarek
from switch_env import switch_env
from gunzip_filtered_vcfs import gunzip_filtered_vcfs
from run_captainachab_workflow import run_captainachab_workflow
from organize_achab_outputs import organize_achab_outputs
from filters import parse_allelic_balance
from cleanup import cleanup
from move_inside_run_dir import move_inside_run_dir

def main():

    if any(a in ("--version", "-V") for a in sys.argv[1:]):
        print(__version__)
        sys.exit(0)

    parser = argparse.ArgumentParser(description="Orchestrate the MobiCorail pipeline")
    parser.add_argument("run_subdir", help="Run subdirectory name (e.g. 250102_NBXXXXXX_0000_XXXXXXXXXX).")
    parser.add_argument("run_id", help="Run identifier (e.g. 250102_UMAI_hg19).")
    parser.add_argument("--status", default="1", help="Value for status field.")
    parser.add_argument("--cleanup", action="store_true", help="Perform cleanup after Sarek run.")
    parser.add_argument("--bam_dir", help="Start at variant calling step, should be a directory in absolute path.")
    parser.add_argument("--hg38", action="store_true", help="Use pathways for HG38 analysis.")
    parser.add_argument("--samples", help="Comma-separated list of samples to restrict analysis to (e.g. CSG1234,CAD6789).")
    parser.add_argument("--caller", help="Comma-separated list of variant callers from Sarek to use (e.g. haplotypecaller,deepvariant). Mutect2 is provided by default.")
    parser.add_argument("--bed", help="Absolute path for BED file to use as intervals in Sarek JSON for analysis.")
    parser.add_argument("--genomeref", help="Absolute path for genome reference to use for analysis (must be FASTA).")
    parser.add_argument("--sarekonly", action="store_true", help="Only use Sarek and exit the pipeline.")
    parser.add_argument("--pathout", help="Absolute path to the central base work directory where all pipeline outputs will be created.")
    parser.add_argument("--sequencer_runs", help="Absolute path to the base directory containing raw FastQs (BEWARE : THE MAIN OUTDIR WILL BE STORED IN THIS PATH IN THE END).")
    parser.add_argument("--allelicbalance", type=parse_allelic_balance, help="Allelic balance filter range as two floats separated by a comma (by default : 0.01,0.39).")
    parser.add_argument("--umi", action="store_true", help="Load a specific template in HG38 for UMI structures.")
    parser.add_argument("-c", "--config", help="Absolute path to your config file for Sarek.")
    parser.add_argument("--version", action="version", version=__version__, help="Print MobiCorail version and exit without running the pipeline.")
    args = parser.parse_args()

    # Print error and exit
    def error_and_exit(msg):
        print(f"[ERROR] {msg}", file=sys.stderr)
        sys.exit(1)

    # Define run directory
    if args.sequencer_runs:
        if not os.path.isabs(args.sequencer_runs):
            error_and_exit("Should be an absolute path to SEQUENCER RUNS DIRECTORY.")
        if not os.path.isdir(args.sequencer_runs):
            error_and_exit(f"Path directory doesn't exist: {args.sequencer_runs}")
        RUNS_BASE = args.sequencer_runs
    else:
        RUNS_BASE = "/path/to/chu-ngs/NEXTSEQ/runs"
    run_dir = os.path.join(RUNS_BASE, args.run_subdir)
    os.makedirs(run_dir, exist_ok=True)

    # Setup logging (console + file)
    log_path = os.path.join(run_dir, f"{args.run_id}_MobiCorail.log")
    log_f = open(log_path, 'w')
    class LoggerTee:
        def __init__(self, *streams): self.streams = streams
        def write(self, text):
            for s in self.streams: s.write(text)
        def flush(self):
            for s in self.streams: s.flush()
    sys.stdout = LoggerTee(sys.__stdout__, log_f)
    sys.stderr = LoggerTee(sys.__stderr__, log_f)

    try:
        # Constants and templates
        TEMPLATE_CSV = "/path/to/softs/MobiCorail/Template-Sarek-Mosaique-CSV-V1_input.csv"
        TEMPLATE_JSON_SAREK = "/path/to/softs/MobiCorail/Template-Sarek-Mosaique-PARAMS-V1_inputs.json"
        TEMPLATE_JSON_SAREK_HG38 = "/path/to/softs/MobiCorail/Template-Sarek-Mosaique-PARAMS-V1-HG38_inputs.json"
        TEMPLATE_JSON_SAREK_UMI = "/path/to/softs/MobiCorail/Template-Sarek-Mosaique-PARAMS-V1_UMI_inputs.json"
        TEMPLATE_JSON_ACHAB = "/path/to/softs/MobiCorail/Template-Sarek-Mosaique-CAPTAINACHAB-V1_inputs.json"
        TEMPLATE_JSON_ACHAB_HG38 = "/path/to/softs/MobiCorail/Template-Sarek-Mosaique-CAPTAINACHAB-V1-HG38_inputs.json"
        CONDA_SH = "/path/to/Softs/miniconda/etc/profile.d/conda.sh"
        CONDA_ENV_NF = "/path/to/conda_envs/NFEnv"
        CONDA_ENV_GATK = "/path/to/conda_envs/gatk4.6Env"

        # Execute MobiCorail steps #
        # Initial checks
        fastq_dir, samples, mosaic_dir = perform_initial_checks(
            run_dir=run_dir,
            template_csv=TEMPLATE_CSV,
            template_json_sarek=TEMPLATE_JSON_SAREK,
            template_json_sarek_hg38=TEMPLATE_JSON_SAREK_HG38,
            template_json_sarek_umi=TEMPLATE_JSON_SAREK_UMI,
            template_json_captainachab=TEMPLATE_JSON_ACHAB,
            template_json_captainachab_hg38=TEMPLATE_JSON_ACHAB_HG38,
            conda_sh=CONDA_SH,
            conda_env_nf=CONDA_ENV_NF,
            conda_env_gatk=CONDA_ENV_GATK,
            run_id=args.run_id,
            args=args,
            version_str=__version__
        )

	# Check if samples exist in the run_subdir/FastQs
        if args.samples:
            samplesList = args.samples.split(',')
            missing = [s for s in samplesList if s not in samples]
            if missing:
                error_and_exit(
                    f"Sample(s) not found in FastQs directory: {', '.join(missing)}\n"
                    f"Samples found: {', '.join(samples.keys())}\n"
                    f"Try again."
                )
            samples = {s: info for s, info in samples.items() if s in samplesList}
            print(f"✔ Restrict analysis to these samples: {', '.join(samples.keys())}")

        # Create CSV and JSON for Sarek input (one line per sample in CSV and one JSON per analysis), then launch nextflow pipeline
        out_csv = create_csv_sarek(samples, mosaic_dir, args, TEMPLATE_CSV)
        json_path = create_json_sarek(mosaic_dir, args, TEMPLATE_JSON_SAREK, TEMPLATE_JSON_SAREK_HG38, out_csv, error_and_exit)

        # Execute NF-core pipeline
        launch_nextflow_sarek(mosaic_dir, json_path, CONDA_SH, CONDA_ENV_NF, args)

        # Post processing
        if not args.sarekonly:
            switch_env(CONDA_SH, CONDA_ENV_GATK)
            gunzip_filtered_vcfs(mosaic_dir, samples, error_and_exit, callers=args.caller)

        # Run CaptainAchab workflow
        if not args.sarekonly:
            run_captainachab_workflow(
                mosaic_dir, args,
                TEMPLATE_JSON_ACHAB, TEMPLATE_JSON_ACHAB_HG38,
                CONDA_SH, CONDA_ENV_GATK,
                error_and_exit,
                callers=args.caller
            )

        # Cleanup the repository
        if args.cleanup:
            cleanup(mosaic_dir, samples.keys(), callers=args.caller)

        # Organize, filter and then, move MobiCorail repository into the run directory
        # Organizing
        if not args.sarekonly:
            organize_achab_outputs(mosaic_dir, samples.keys())

        # Determine allelic balance range
            if args.allelicbalance:
                min_ab, max_ab = args.allelicbalance
            else:
                min_ab, max_ab = 0.01, 0.39
        # Call filters.py via subprocess
            filter_script_path = os.path.join(SCRIPT_DIR, "filters.py")
            achab_dir = os.path.join(mosaic_dir, "achab")
            filter_cmd = (
                f". {CONDA_SH} && conda activate {CONDA_ENV_GATK} && "
                f"python {filter_script_path} {achab_dir} {min_ab} {max_ab}"
            )
            subprocess.run(filter_cmd, shell=True, executable="/bin/bash", check=True)

        #Then, move the MobiCorail rep inside the run directory
        move_inside_run_dir(run_dir, mosaic_dir)

        print("✔ Bioinformatics analysis completed!")
        sys.exit(0)

    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr)
        sys.exit(1)

    finally:
        sys.stdout = sys.__stdout__
        sys.stderr = sys.__stderr__
        if not log_f.closed:
            log_f.flush()
            log_f.close()
        gc.collect()

if __name__ == "__main__":
    main()
