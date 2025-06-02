#!/usr/bin/env python3
#SBATCH directives (if submitted directly)
#SBATCH --job-name=NF-core_Sarek_prepare_mosaic
#SBATCH --partition=prod

__author__ = 'Jean-Charles DELMAS'
__edit__ = 'No one yet'
__license__ = 'GNU General Public License'
__version__ = '0.0.1'
__email__ = 'jean-charles.delmas@chu-montpellier.Fr'
__status__ = 'test'

"""
Script overview:
This script prepares and launches a Sarek NF-core analysis (mutect2) with CaptainAchab post-processing.

Main steps:
1. Perform initial checks (directories, templates, environments, FASTQs).
2. Generate the sample CSV from the template.
3. Create the main JSON for the Sarek pipeline.
4. Run Nextflow Sarek pipeline.
5. Switch Conda environment to Exome_prod.
6. Gunzip filtered VCFs.
7. Prepare and launch CaptainAchab workflows in batches of 6.
8. Optional cleanup of intermediate files.
"""

import os
import sys
import argparse
import shutil
import glob
import csv
import json
import subprocess
import time
from pathlib import Path

# Print error and exit
def error_and_exit(msg):
    print(f"[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)

# Perform all initial resource and input checks
def perform_initial_checks(
    run_dir,
    template_csv,
    template_json_sarek,
    template_json_captainachab,
    conda_sh,
    conda_env_nf,
    conda_env_exome,
    run_id
):
    print("=== Starting initial checks ===")

    # Check run directory exists
    if not os.path.isdir(run_dir):
        error_and_exit(f"Run directory not found: {run_dir}")
    print(f"✔ Run directory found: {run_dir}")

    # Check template CSV
    if not os.path.isfile(template_csv):
        error_and_exit(f"Template CSV for Sarek not found: {template_csv}")
    print(f"✔ Template CSV for Sarek found: {template_csv}")

    # Check template JSON
    if not os.path.isfile(template_json_sarek):
        error_and_exit(f"Sarek Template JSON for Sarek not found: {template_json_sarek}")
    print(f"✔ Sarek Template JSON for Sarek found: {template_json_sarek}")
    try:
        with open(template_json_sarek) as jf:
            json.load(jf)
        print("✔ Template JSON is valid JSON.")
    except json.JSONDecodeError as e:
        error_and_exit(f"Template JSON syntax error: {e}")

    if not os.path.isfile(template_json_captainachab):
        error_and_exit(f"Template JSON for CaptainAchab not found: {template_json_captainachab}")
    print(f"✔ Template JSON for CaptainAchab found: {template_json_captainachab}")
    try:
        with open(template_json_captainachab) as jf:
            json.load(jf)
        print("✔ CaptainAchab Template JSON is valid JSON.")
    except json.JSONDecodeError as e:
        error_and_exit(f"CaptainAchab Template JSON syntax error: {e}")

    # Check conda scripts and environments
    if not os.path.isfile(conda_sh):
        error_and_exit(f"Conda activation script not found: {conda_sh}")
    print(f"✔ Conda activation script found: {conda_sh}")

    if not os.path.isdir(conda_env_nf):
        error_and_exit(f"Conda environment NF-core not found: {conda_env_nf}")
    print(f"✔ Conda environment NF-core found: {conda_env_nf}")

    if not os.path.isdir(conda_env_exome):
        error_and_exit(f"Conda environment Exome_prod not found: {conda_env_exome}")
    print(f"✔ Conda environment Exome_prod found: {conda_env_exome}")

    # Check FastQs
    fastq_dir = os.path.join(run_dir, "FastQs")
    if not os.path.isdir(fastq_dir):
        error_and_exit(f"FastQs directory not found: {fastq_dir}")
    print(f"✔ FastQs directory found: {fastq_dir}")

    r1_files = glob.glob(os.path.join(fastq_dir, "*_R1_001.fastq.gz"))
    r2_files = glob.glob(os.path.join(fastq_dir, "*_R2_001.fastq.gz"))
    print(f"✔ Found {len(r1_files)} R1 files and {len(r2_files)} R2 files")

    # Pair R1/R2 into samples
    samples = {}
    for fq in r1_files:
        sample = os.path.basename(fq).split("_")[0]
        samples.setdefault(sample, {})["R1"] = fq
    for fq in r2_files:
        sample = os.path.basename(fq).split("_")[0]
        samples.setdefault(sample, {})["R2"] = fq

    # Exclude 'Undetermined'
    samples = {s: info for s, info in samples.items() if not s.startswith("Undetermined")}

    # Check completeness
    incomplete = []
    for samp, info in samples.items():
        missing = []
        if "R1" not in info:
            missing.append("R1")
        if "R2" not in info:
            missing.append("R2")
        if missing:
            incomplete.append((samp, missing))
    if incomplete:
        for samp, miss in incomplete:
            print(f"[ERROR] Sample {samp} incomplete, missing: {', '.join(miss)}", file=sys.stderr)
        error_and_exit("Aborting due to incomplete FASTQ pairs.")
    print(f"✔ All FASTQ pairs complete: {len(samples)} samples (excluding Undetermined FASTQs).")

    # Relocate workspace under central directory
    CENTRAL_BASE = 'path/to/central/workspace'
    mosaic_dir = os.path.join(CENTRAL_BASE, f"Sarek_mosaique_{run_id}")
    try:
        os.makedirs(mosaic_dir, exist_ok=True)
        print(f"✔ Mosaic directory created or exists: {mosaic_dir}")
    except Exception as e:
        error_and_exit(f"Failed to create output directory {mosaic_dir}: {e}")

    print("=== Initial checks completed ===")

    # Symlink FastQs
    fastq_symlink_dir = os.path.join(mosaic_dir, 'fastqs_symlink')
    try:
        os.makedirs(fastq_symlink_dir, exist_ok=True)
        print(f"✔ Created fastqs_symlink dir: {fastq_symlink_dir}")
        for fq in glob.glob(os.path.join(fastq_dir, '*.fastq.gz')):
            link_name = os.path.join(fastq_symlink_dir, os.path.basename(fq))
            if not os.path.islink(link_name):
                os.symlink(fq, link_name)
        print(f"✔ Linked {len(os.listdir(fastq_symlink_dir))} FASTQ files into fastqs_symlink")
    except Exception as e:
        error_and_exit(f"Failed to create FASTQ symlinks: {e}")

    return fastq_dir, samples, mosaic_dir

# Cleanup Sarek_mosaique
def cleanup_mosaic(mosaic_dir, sample_names):
    print("\n=== Cleaning up Sarek_mosaique ===")

    # Preprocessing: keep only 'recalibrated'
    prep_dir = os.path.join(mosaic_dir, "preprocessing")
    if os.path.isdir(prep_dir):
        print("Cleaning preprocessing directory...")
        for entry in os.listdir(prep_dir):
            if entry != "recalibrated":
                shutil.rmtree(os.path.join(prep_dir, entry), ignore_errors=True)
                print(f"✔ Removed preprocessing subdir: {entry}")

    # Remove work and reference
    for d in ('work', 'reference'):
        dpath = os.path.join(mosaic_dir, d)
        if os.path.isdir(dpath):
            shutil.rmtree(dpath, ignore_errors=True)
            print(f"✔ Removed {d} directory")

    # Variant calling cleanup
    vc_base = os.path.join(mosaic_dir, "variant_calling", "mutect2")
    vcf_mutect2_removed = []
    skip_cleanup = True
    if os.path.isdir(vc_base):
        print("Checking if all samples contain only filtered VCFs...")
        for sample in sample_names:
            sample_dir = os.path.join(vc_base, sample)
            if os.path.isdir(sample_dir):
                for fname in os.listdir(sample_dir):
                    if not (fname.endswith('.filtered.vcf') or fname.endswith('.filtered.vcf.gz')):
                        skip_cleanup = False
                        break
            if not skip_cleanup:
                break
        if skip_cleanup:
            print("✔ All samples contain only filtered VCFs. Skipping cleanup for variant_calling/mutect2.")
        else:
            print("Cleaning variant_calling/mutect2 directories...")
            for sample in sample_names:
                sample_dir = os.path.join(vc_base, sample)
                if os.path.isdir(sample_dir):
                    for fname in os.listdir(sample_dir):
                        if fname.endswith('.filtered.vcf') or fname.endswith('.filtered.vcf.gz'):
                            continue  # Keep only filtered VCFs (compressed or not)
                        path = os.path.join(sample_dir, fname)
                        if os.path.isdir(path):
                            shutil.rmtree(path, ignore_errors=True)
                            vcf_mutect2_removed.append(f"{sample}/{fname}")
                        else:
                            os.remove(path)
                            vcf_mutect2_removed.append(f"{sample}/{fname}")
            if vcf_mutect2_removed:
                print(f"✔ Removed intermediate in variant_calling/mutect2: {', '.join(vcf_mutect2_removed)}")

    # Cromwell cleanup
    for cromwell_dir in ["cromwell-executions", "cromwell-workflow-logs"]:
        full_path = os.path.join(mosaic_dir, cromwell_dir)
        if os.path.isdir(full_path):
            print("Cleaning cromwell directories...")
            shutil.rmtree(full_path, ignore_errors=True)
            print(f"✔ Removed {cromwell_dir} directory")

    # Cleanup Achab dir by removing duplicated VCF files
    achab_captainachab_dir = os.path.join(mosaic_dir, "achab", "CaptainAchab")
    vcf_removed = []
    if os.path.isdir(achab_captainachab_dir):
        print("Cleaning duplicated VCF files in achab/CaptainAchab...")
        vcf_files = [f for f in os.listdir(achab_captainachab_dir) if f.endswith(".vcf")]
        for f in vcf_files:
            os.remove(os.path.join(achab_captainachab_dir, f))
            vcf_removed.append(f)
        if vcf_removed:
            print(f"✔ Removed duplicated VCF files in achab/CaptainAchab: {', '.join(vcf_removed)}")

    # Cleanup .nextflow folder
    nextflow_dir = os.path.join(mosaic_dir, ".nextflow")
    if os.path.isdir(nextflow_dir):
        try:
            shutil.rmtree(nextflow_dir)
            print(f"✔ Removed directory: {nextflow_dir}")
        except Exception as e:
            print(f"Failed to remove {nextflow_dir}: {e}")

    print("=== Cleanup completed ===")

def organize_achab_outputs(mosaic_dir, sample_names):
    """
    Organizes CaptainAchab outputs:
    - Recursively finds all files under mosaic_dir/achab whose filenames contain a sample name anywhere.
    - Moves these files into mosaic_dir/achab/CaptainAchab/<sample>/
    - Prints a single summary per sample listing all files moved for that sample.
    - Cleans up empty directories (including inside CaptainAchab).
    """
    import os
    import shutil
    from collections import defaultdict

    achab_dir = os.path.join(mosaic_dir, "achab")
    captainachab_dir = os.path.join(achab_dir, "CaptainAchab")
    files_to_move = []
    # Dictionary: sample -> list of moved files (relative paths)
    moved_files_by_sample = defaultdict(list)

    # Recursively traverse all files under achab/
    for root, dirs, files in os.walk(achab_dir):
        for fname in files:
            matched_sample = None
            for sample in sample_names:
                # Match if the sample name appears anywhere in the file name
                if sample in fname:
                    matched_sample = sample
                    break
            if matched_sample:
                src = os.path.join(root, fname)
                dst_dir = os.path.join(captainachab_dir, matched_sample)
                dst = os.path.join(dst_dir, fname)
                files_to_move.append((src, dst_dir, dst, matched_sample))

    # Move all identified files to the appropriate sample directory
    for src, dst_dir, dst, sample in files_to_move:
        os.makedirs(dst_dir, exist_ok=True)
        if os.path.abspath(src) != os.path.abspath(dst):
            shutil.move(src, dst)
            # Store relative path for nicer display
            moved_files_by_sample[sample].append(os.path.relpath(dst, mosaic_dir))

    # Print summary per sample
    if not moved_files_by_sample:
        print("⚠️  No files were found containing any sample name under achab/. Check your sample names and directory content.")
    else:
        for sample, files in sorted(moved_files_by_sample.items()):
            print(f"Sample '{sample}': {len(files)} files moved:")
            for f in sorted(files):
                print(f"  - {f}")

    # Remove empty directories, including inside CaptainAchab
    for root, dirs, files in os.walk(achab_dir, topdown=False):
        if not dirs and not files:
            try:
                os.rmdir(root)
            except Exception:
                pass
    print("=== Organization completed ===")

def auto_move_and_cleanup(mosaic_dir: str):
    """
    For each file in the mosaic_dir, creates a subdirectory based on a part of the filename (e.g. the sample name),
    moves the file into that subdirectory, and then removes any empty directories left behind.
    Prints a summary of actions performed.
    """
    print("\n=== Classifying files and removing empty directories ===")
    base = Path(mosaic_dir)
    counts = {}
    # Move files into corresponding subdirectories (always create subdirectory)
    for file in base.rglob('*'):
        if not file.is_file():
            continue
        sample_name = file.name.split('_')[0]
        subdir = base / sample_name
        subdir.mkdir(exist_ok=True)
        dest = subdir / file.name
        shutil.move(str(file), str(dest))
        counts[sample_name] = counts.get(sample_name, 0) + 1
    for name, cnt in counts.items():
        print(f"✔ Moved {cnt} files into {name}")
    # Remove any empty directories
    for sub in sorted(base.rglob('*'), reverse=True):
        if sub.is_dir() and not any(sub.iterdir()):
            sub.rmdir()
            print(f"✔ Removed empty directory: {sub.relative_to(base)}")
    print("✔ Classification and cleanup tasks completed")

def move_sarek_mosaique_inside_run_dir(run_dir, mosaic_dir, max_rsync_attempts=5):
    """
    Synchronize Sarek_mosaique into the run_dir using rsync, skipping fastqs_symlink.
    Once transfer is complete, try to remove the (old) mosaic_dir.
    If deletion fails because the directory is not empty, rerun rsync for any remaining files and retry removal (up to max_rsync_attempts).
    """
    print(f"\n=== Syncing the Sarek_mosaique dir into {run_dir} with rsync ===")
    destination = os.path.join(run_dir, "Sarek_mosaique")
    os.makedirs(destination, exist_ok=True)
    src = os.path.join(mosaic_dir, "")
    dst = os.path.join(destination, "")
    exclude = "fastqs_symlink"

    attempt = 1
    while attempt <= max_rsync_attempts:
        print(f"\n[Attempt {attempt}] Rsync from {src} to {dst} (excluding {exclude})")
        cmd = ["rsync", "-avh", "--exclude", exclude, src, dst]
        try:
            subprocess.run(cmd, check=True)
            print("✔ rsync completed successfully.")
        except subprocess.CalledProcessError as e:
            print(f"Error during rsync: {e}")
            sys.exit(1)

        # Try to remove the source directory
        print(f"→ Attempting to remove temporary directory {mosaic_dir}")
        try:
            shutil.rmtree(mosaic_dir)
            print(f"✔ Temporary directory {mosaic_dir} deleted.")
            break
        except Exception as e:
            # Directory not empty, check what remains
            if os.path.isdir(mosaic_dir):
                remaining = []
                for root, dirs, files in os.walk(mosaic_dir):
                    for name in files:
                        remaining.append(os.path.join(root, name))
                    for name in dirs:
                        remaining.append(os.path.join(root, name))
                if remaining:
                    print(f"Directory {mosaic_dir} not empty, {len(remaining)} items remain. Will retry rsync and removal.")
                    time.sleep(1)  # brief pause between attempts
                    attempt += 1
                    continue
            print(f"Error while deleting the old directory {mosaic_dir}: {e}")
            break
    else:
        print(f"Unable to fully delete {mosaic_dir} after {max_rsync_attempts} attempts.")
        if os.path.isdir(mosaic_dir):
            remaining = []
            for root, dirs, files in os.walk(mosaic_dir):
                for name in files:
                    remaining.append(os.path.join(root, name))
                for name in dirs:
                    remaining.append(os.path.join(root, name))
            if remaining:
                print(f"Remaining files/directories in {mosaic_dir}:")
                for item in remaining:
                    print(f"  - {item}")

    print(f"✔ Sarek_mosaique synchronized in {destination}")

###################################################################################
##################################### M A I N #####################################
###################################################################################

def main():
    parser = argparse.ArgumentParser(
        description="Prepare the CSV and JSON inputs for a Sarek NF-core run"
    )
    parser.add_argument("run_subdir", help="Run subdirectory name (e.g. 250102_NB501631_0262_AHH7J7AFX7)")
    parser.add_argument("run_id", help="Run identifier (e.g. MOS001_250201)")
    parser.add_argument("--status", default="1", help="Value for status field")
    parser.add_argument("--cleanup", action="store_true", help="Perform cleanup after Sarek run")
    args = parser.parse_args()

    RUNS_BASE = "path/to/runs"
    run_dir = os.path.join(RUNS_BASE, args.run_subdir)

    # Setup logging (console + file)
    log_path = os.path.join(run_dir, f"{args.run_id}_sarek_mosaic.log")
    log_f = open(log_path, 'w')
    class LoggerTee:
        def __init__(self, *streams): self.streams = streams
        def write(self, text):
            for s in self.streams: s.write(text)
        def flush(self):
            for s in self.streams: s.flush()
    sys.stdout = LoggerTee(sys.__stdout__, log_f)
    sys.stderr = LoggerTee(sys.__stderr__, log_f)

    print("Bioinformatics analysis pending...")
    try:
        TEMPLATE_CSV = "path/to/template.csv"
        TEMPLATE_JSON_SAREK = "path/to/template_sarek.json"
        TEMPLATE_JSON_CAPTAINACHAB = "path/to/template_captainachab.json"
        CONDA_SH = "path/to/conda.sh"
        CONDA_ENV_NF = "path/to/conda/NF-core"
        CONDA_ENV_EXOME = "path/to/conda/Exome_prod"

        # Initial checks and workspace setup
        fastq_dir, samples, mosaic_dir = perform_initial_checks(
            run_dir,
            TEMPLATE_CSV,
            TEMPLATE_JSON_SAREK,
            TEMPLATE_JSON_CAPTAINACHAB,
            CONDA_SH,
            CONDA_ENV_NF,
            CONDA_ENV_EXOME,
            args.run_id
        )

        # Create CSV
        print("\n=== Creating CSV ===")
        out_csv = os.path.join(mosaic_dir, f"{args.run_id}_sarek.csv")
        shutil.copy(TEMPLATE_CSV, out_csv)
        print(f"✔ Copied template CSV to: {out_csv}")
        with open(out_csv, 'a', newline='') as outf:
            writer = csv.writer(outf)
            for sample in sorted(samples):
                info = samples[sample]
                writer.writerow([sample, args.status, sample, 1, info['R1'], info['R2']])

        # Create JSON
        print("\n=== Creating JSON ===")
        out_json = os.path.join(mosaic_dir, f"{args.run_id}_sarek_inputs.json")
        with open(TEMPLATE_JSON_SAREK) as jf:
            data = json.load(jf)
        data['input'] = os.path.abspath(out_csv)
        data['outdir'] = os.path.abspath(mosaic_dir)
        with open(out_json, 'w') as jf:
            json.dump(data, jf, indent=2)
        print(f"✔ Generated JSON: {out_json}")

        # Launch Nextflow Sarek
        achab_dir = os.path.join(mosaic_dir, "achab")
        if os.path.isdir(achab_dir) and os.listdir(achab_dir):
            print("✔ Achab folder already exists and not empty : avoiding Sarek's launch.")
        else:
            print("\n=== Launching Nextflow Sarek Pipeline ===")
            os.chdir(mosaic_dir)
            cmd_nf = (
                f". {CONDA_SH} && conda activate {CONDA_ENV_NF} && "
                f"nextflow run path/to/sarek/main.nf "
                f"-c path/to/config/sarek_mosaic.config "
                f"-resume -params-file {out_json}"
            )
            print(f"-> {cmd_nf}")
            subprocess.run(cmd_nf, shell=True, check=True, executable='/bin/bash')
            print("✔ Nextflow pipeline completed successfully.")

        # Switch to Exome_prod
        print("\n=== Switching Conda environment from NF-core to Exome_prod ===")
        subprocess.run(f". {CONDA_SH} && conda deactivate", shell=True, executable='/bin/bash', check=True)
        print("✔ NF-core environment deactivated")
        subprocess.run(f". {CONDA_SH} && conda activate {CONDA_ENV_EXOME}", shell=True, executable='/bin/bash', check=True)
        print("✔ Exome_prod environment activated")

        # Gunzip filtered VCFs
        achab_dir = os.path.join(mosaic_dir, "achab")
        if os.path.isdir(achab_dir) and os.listdir(achab_dir):
            print("✔ Achab folder already exists and not empty : avoiding gunzip VCF files.")
        else:
            print("\n=== Gunzipping filtered VCFs ===")
            vc2 = os.path.join(mosaic_dir, 'variant_calling', 'mutect2')
            gunzipped = []
            for sample in sorted(samples):
                gz = os.path.join(vc2, sample, f"{sample}.mutect2.filtered.vcf.gz")
                if not os.path.isfile(gz):
                    error_and_exit(f"Missing filtered VCF for {sample}: {gz}")
                subprocess.run(f"gunzip -f {gz}", shell=True, check=True)
                gunzipped.append(sample)
            print(f"✔ Gunzipped VCFs for: {', '.join(gunzipped)}")

        # Processing CaptainAchab in batches of 12
        achab_dir = os.path.join(mosaic_dir, "achab")
        if os.path.isdir(achab_dir) and os.listdir(achab_dir):
            print("✔ Achab folder already exists and not empty : skipping CaptainAchab's launch.")
        else:
            print("\n=== Launching CaptainAchab Workflow ===")
            achab_dir = os.path.join(mosaic_dir, 'achab')
            os.makedirs(achab_dir, exist_ok=True)
            print(f"✔ Achab directory ready: {achab_dir}")

            def achab_json(sample):
                vcf_path = os.path.join(vc2, sample, f"{sample}.mutect2.filtered.vcf")
                json_out = os.path.join(achab_dir, f"{args.run_id}_{sample}_captainachab_inputs.json")
                achab_outdir = os.path.join(mosaic_dir, "achab", "CaptainAchab")
                os.makedirs(achab_dir, exist_ok=True)
                with open(TEMPLATE_JSON_CAPTAINACHAB) as jf:
                    data_captain = json.load(jf)
                data_captain['captainAchab.sampleID'] = f"{sample}_{sample}"
                data_captain['captainAchab.inputVcf'] = vcf_path
                data_captain['captainAchab.outDir'] = achab_outdir
                with open(json_out, 'w') as jf:
                    json.dump(data_captain, jf, indent=2)
                print(f"✔ Achab JSON written for sample {sample}: {json_out}")

            def achab_script(sample):
                json_in = os.path.join(achab_dir, f"{args.run_id}_{sample}_captainachab_inputs.json")
                log_file = os.path.join(achab_dir, f"{sample}_captainAchab.log")
                cmd = (
                    f". {CONDA_SH} && "
                    f"conda activate {CONDA_ENV_EXOME} && "
                    f"bash path/to/cww.sh --exec path/to/cromwell.jar "
                    f"--wdl path/to/captainAchab.wdl --input {json_in} "
                    f"--option path/to/cromwell_option_nocaching.json "
                    f"--conf path/to/SLURM_nodb_nocaching.conf "
                    f"> {log_file} 2>&1"
                )
                subprocess.Popen(cmd, shell=True, executable='/bin/bash')

            def wait_sample(batch):
                print(f"Waiting for one of: {batch}")
                while True:
                    for sample in batch:
                        log = os.path.join(achab_dir, f"{sample}_captainAchab.log")
                        if not os.path.isfile(log):
                            continue
                        lines = open(log).read().splitlines()
                        if not lines:
                            continue
                        last = lines[-1]
                        # If error detected, delete log and relaunch, but keep in batch
                        if 'CromWrap version : 1.0.0 - ERROR' in lines or any('failed' in l.lower() for l in lines):
                            print(f"CaptainAchab error detected for {sample}, deleting log and relaunching.")
                            os.remove(log)
                            achab_json(sample)
                            achab_script(sample)
                            continue  # stay in batch, wait for successful completion
                        if 'CromWrap version : 1.0.0' in last and 'Done' in last:
                            print(f"Sample finished: {sample}, removing from the batch.")
                            return sample  # only then is it removed from the batch
                    time.sleep(180)

            batch = []
            for sample in sorted(samples):
                log_file = os.path.join(achab_dir, f"{sample}_captainAchab.log")
                should_rerun = True
                if os.path.isfile(log_file):
                    with open(log_file, "r") as lf:
                        lines = lf.read().splitlines()
                        if lines:
                            last_line = lines[-1]
                            if "CromWrap version : 1.0.0" in last_line and "Done" in last_line:
                                print(f"✔ {sample}: Achab log already finished, skipping re-run.")
                                should_rerun = False  # do NOT delete log!
                if should_rerun:
                    if os.path.isfile(log_file):
                        os.remove(log_file)
                        print(f"Deleted existing log for {sample}.")
                    achab_json(sample)
                    achab_script(sample)
                    print(f"✔ {sample}: Achab workflow (re)launched.")
                else:
                    print(f"→ {sample} added to batch without relaunching Achab.")
                batch.append(sample)
                if len(batch) >= 12:
                    done = wait_sample(batch)
                    batch.remove(done)
            while batch:
                done = wait_sample(batch)
                batch.remove(done)
            print("✔ All CaptainAchab jobs completed.")

        # Optional cleanup
        if args.cleanup:
            print("\n=== Cleanup ===")
            print("Removing useless folders, files and keeping :\nCRAM files recalibrated\nVCFs files (only filtered)\nExcel files generated by CaptainAchab\nProcessing ... (it takes time)")
            cleanup_mosaic(mosaic_dir, samples.keys())
            print(f"✔ Cleaning task completed for {args.run_id}")

    except subprocess.CalledProcessError as e:
        error_and_exit(f"\nNextflow pipeline failed (code {e.returncode})")
    except Exception as e:
        error_and_exit(str(e))
    finally:
        organize_achab_outputs(mosaic_dir, samples.keys())
        #auto_move_and_cleanup(mosaic_dir)
        move_sarek_mosaique_inside_run_dir(run_dir, mosaic_dir)
        print("\nBioinformatics analysis completed!")
        log_f.close()

if __name__ == "__main__":
    main()
