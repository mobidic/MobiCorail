import os
import sys
import glob
import json

def error_and_exit(msg):
    print(f"[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)

# Perform all initial resource and input checks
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
    version_str="unknown"
):

    # Check MobiCorail's version
    print(f"\n============= MOBICORAIL PIPELINE VERSION : {version_str} =============\n")
    try:
        project_root = os.path.dirname(os.path.dirname(__file__))
        banner_path = os.path.join(project_root, "MobiCorail_print.txt")
        with open(banner_path, "r", encoding="utf-8") as _bf:
            print(_bf.read(), end="")
        time.sleep(10)
    except FileNotFoundError:
        pass

    print("\n\n=== Starting initial checks ===")

    # Check run directory exists
    if not os.path.isdir(run_dir):
        error_and_exit(f"Run directory not found: {run_dir}")
    print(f"✔ Run directory found: {run_dir}")

    # Check BAMs if --bam_dir
    if args.bam_dir:
        if not os.path.isabs(args.bam_dir):
            error_and_exit("Should be an absolute path to BAM directory")
        if not os.path.isdir(args.bam_dir):
            error_and_exit(f"BAM/CRAM directory not found in : {args.bam_dir}")  # <- f-string fix
        bam_files = glob.glob(os.path.join(args.bam_dir, "*.bam"))
        bai_files = glob.glob(os.path.join(args.bam_dir, "*.bai"))
        cram_files = glob.glob(os.path.join(args.bam_dir, "*.cram"))
        crai_files = glob.glob(os.path.join(args.bam_dir, "*.crai"))
        samples = {}
        for f in bam_files:
            sample = os.path.basename(f).split(".")[0]
            if sample not in samples:
                samples[sample] = {"bam": f}
        for  f in cram_files:
            sample = os.path.basename(f).split(".")[0]
            samples[sample] = {"bam": f}
        if not samples:
            error_and_exit("ERROR: no BAM/CRAM found")
        print(f"{len(samples)} samples detected from BAM/CRAM files")

    # Check template CSV
    if not os.path.isfile(template_csv):
        error_and_exit(f"Template CSV for Sarek not found: {template_csv}")
    print(f"✔ Template CSV for Sarek found: {template_csv}")

    # Check templates JSON
    # --- Sarek ---
    if args.umi:
        # UMI template for Sarek (independent of hg38)
        if not os.path.isfile(template_json_sarek_umi):
            error_and_exit(f"Template JSON for Sarek UMI not found: {template_json_sarek_umi}")
        print(f"✔ Template JSON for Sarek UMI found: {template_json_sarek_umi}")
        try:
            with open(template_json_sarek_umi) as jf:
                json.load(jf)
            print("✔ Sarek Template JSON UMI is valid JSON.")
        except json.JSONDecodeError as e:
            error_and_exit(f"Sarek Template JSON UMI syntax error: {e}")

    elif args.hg38:
        # HG38 template for Sarek (no UMI)
        if not os.path.isfile(template_json_sarek_hg38):
            error_and_exit(f"Sarek Template JSON HG38 for Sarek not found: {template_json_sarek_hg38}")
        print(f"✔ Sarek Template JSON HG38 for Sarek found: {template_json_sarek_hg38}")
        try:
            with open(template_json_sarek_hg38) as jf:
                json.load(jf)
            print("✔ Template JSON HG38 is valid JSON.")
        except json.JSONDecodeError as e:
            error_and_exit(f"Template JSON HG38 syntax error: {e}")

    else:
        # Classic template (neither hg38 nor umi)
        if not os.path.isfile(template_json_sarek):
            error_and_exit(f"Sarek Template JSON for Sarek not found: {template_json_sarek}")
        print(f"✔ Sarek Template JSON for Sarek found: {template_json_sarek}")
        try:
            with open(template_json_sarek) as jf:
                json.load(jf)
            print("✔ Template JSON is valid JSON.")
        except json.JSONDecodeError as e:
            error_and_exit(f"Template JSON syntax error: {e}")

    # --- CaptainAchab ---
    if args.hg38 or args.umi:
        # Only check HG38 Achab when hg38 or umi are passed
        if not os.path.isfile(template_json_captainachab_hg38):
            error_and_exit(f"Template JSON for CaptainAchab HG38 not found: {template_json_captainachab_hg38}")
        print(f"✔ Template JSON for CaptainAchab HG38 found: {template_json_captainachab_hg38}")
        try:
            with open(template_json_captainachab_hg38) as jf:
                json.load(jf)
            print("✔ CaptainAchab Template JSON HG38 is valid JSON.")
        except json.JSONDecodeError as e:
            error_and_exit(f"CaptainAchab Template JSON HG38 syntax error: {e}")
    else:
        # Otherwise use the classic Achab template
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

    if not os.path.isdir(conda_env_gatk):
        error_and_exit(f"Conda environment gatk4.6Env not found: {conda_env_gatk}")
    print(f"✔ Conda environment gatk4.6Env found: {conda_env_gatk}")

    # Check FastQs
    if not args.bam_dir:
        # Use --sequencer_runs if provided (as absolute path); otherwise <run_dir>/FastQs
        fastq_dir = (
            os.path.abspath(getattr(args, "sequencer_runs"))
            if getattr(args, "sequencer_runs", None)
            else os.path.join(run_dir, "FastQs")
        )
        if not os.path.isdir(fastq_dir):
            error_and_exit(f"FastQs directory not found: {fastq_dir}")
        print(f"✔ FastQs directory found: {fastq_dir}")

        r1_files = glob.glob(os.path.join(fastq_dir, "*_R1_001.fastq.gz"))
        r2_files = glob.glob(os.path.join(fastq_dir, "*_R2_001.fastq.gz"))
        print(f"✔ Found {len(r1_files)} R1 files and {len(r2_files)} R2 files")

    # Check BAM if args.bam_dir
    if args.bam_dir:
        if not os.path.isdir(args.bam_dir):
            error_and_exit(f"BAM directory not found: {args.bam_dir}")
        print(f"✔ BAM directory found: {args.bam_dir}")

    # Pair R1/R2 into samples
    if not args.bam_dir:
        samples = {}
        for fq in r1_files:
            sample = os.path.basename(fq).split("_")[0]
            samples.setdefault(sample, {})["R1"] = fq
        for fq in r2_files:
            sample = os.path.basename(fq).split("_")[0]
            samples.setdefault(sample, {})["R2"] = fq

        # Exclude 'Undetermined and H2O'
        samples = {
            s: info
            for s, info in samples.items()
            if not s.startswith("Undetermined") and not s.lower().startswith("h2o")
        }
        
        # Check completeness
        if not args.bam_dir:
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
            print(f"✔ All FASTQ pairs complete: {len(samples)} samples (excluding Undetermined and H2O FASTQs).")
        else:
            incomplete = []
            for samp, info in samples.items():
                missing = []
                has_bam = "bam" in info
                has_bai = "bai" in info
                has_cram = "cram" in info
                has_crai = "crai" in info

                if has_bam:
                    if not has_bai:
                        missing.append("bai (for bam)")
                elif has_cram:
                    if not has_crai:
                        missing.append("crai (for cram)")
                else:
                    missing.append("bam or cram")
                if missing:
                    incomplete.append((samp, missing))
            if incomplete:
                for samp, miss in incomplete:
                    print(f"[ERROR] Sample {samp} incomplete, missing: {', '.join(miss)}", file=sys.stderr)
                error_and_exit("Aborting due to missing BAM/BAI or CRAM/CRAI.")
            print(f"✔ Valid BAM+BAI or CRAM+CRAI found for {len(samples)} samples.")

    # If a Nextflow config was provided, show it
    cfg = getattr(args, "config", None)
    if cfg:
        if not os.path.isabs(cfg):
            error_and_exit("--config must be an absolute path.")
        if not os.path.isfile(cfg):
            error_and_exit(f"Nextflow config file not found: {cfg}")
        print(f"✔ Nextflow config: {cfg}")

    # Relocate workspace under central directory
    pathout = getattr(args, 'pathout', None)
    if pathout:
        if not os.path.isabs(pathout):
            error_and_exit("Should be an absolute path to CENTRAL BASE WORK DIRECTORY.")
        if not os.path.isdir(pathout):
            error_and_exit(f"Path directory doesn't exist: {pathout}")
        CENTRAL_BASE = pathout
    else:
        CENTRAL_BASE = '/scratch/tmp/'

    mosaic_dir = os.path.join(CENTRAL_BASE, f"MobiCorail_{run_id}")
    try:
        os.makedirs(mosaic_dir, exist_ok=True)
        print(f"✔ Mosaic directory created or exists: {mosaic_dir}")
    except Exception as e:
        error_and_exit(f"Failed to create output directory {mosaic_dir}: {e}")

    # Symlink FastQs
    if not args.bam_dir:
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

    print("=== Initial checks completed ===")

    return fastq_dir if not args.bam_dir else None, samples, mosaic_dir
