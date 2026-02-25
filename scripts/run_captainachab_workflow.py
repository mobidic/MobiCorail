import os
import json
import subprocess
import time
import glob
import re


def run_captainachab_workflow(
    mosaic_dir,
    args,
    TEMPLATE_JSON_CAPTAINACHAB,
    TEMPLATE_JSON_ACHAB_HG38,
    CONDA_SH,
    CONDA_ENV_GATK,
    error_and_exit,
    callers=None
):
    """
    Orchestrates CaptainAchab runs per sample and ensures that for each sample
    there is at least one .xlsx produced under achab/CaptainAchab/<sample*>/**.
    If XLSX files are missing for a finished sample, the workflow is relaunched.
    """

    # ---- Parse callers
    if not callers:
        callers = ["mutect2"]
    elif isinstance(callers, str):
        callers = [c.strip().lower() for c in callers.split(",") if c.strip()]
    else:
        callers = [str(c).strip().lower() for c in callers if str(c).strip()]

    # ---- Optional sample filter: --samples "S1,S2,S3"
    selected = None
    if getattr(args, "samples", None):
        selected = [s.strip() for s in re.split(r"[,\s]+", args.samples) if s.strip()]
        print(f"Sample filter (--samples) active: {selected}")

    samples = {}  # e.g., {"HG002": {"caller": "mutect2"}}

    # ---- Collect samples
    if selected:
        # Keep ONLY requested samples that exist as directories under variant_calling/<caller>/<sample>
        found = set()
        for caller in callers:
            vc_dir = os.path.join(mosaic_dir, 'variant_calling', caller)
            if not os.path.isdir(vc_dir):
                continue
            for s in selected:
                sample_dir = os.path.join(vc_dir, s)
                if os.path.isdir(sample_dir):
                    samples[s] = {"caller": caller}
                    found.add(s)
        missing_req = [s for s in selected if s not in found]
        if missing_req:
            error_and_exit(
                "Requested sample(s) not found under variant_calling/<caller>: " +
                ", ".join(missing_req)
            )
    else:
        # Historical auto-detection
        for caller in callers:
            vc_dir = os.path.join(mosaic_dir, 'variant_calling', caller)
            if not os.path.isdir(vc_dir):
                continue
            for subdir in os.listdir(vc_dir):
                full_path = os.path.join(vc_dir, subdir)
                if os.path.isdir(full_path):
                    for fname in os.listdir(full_path):
                        if fname.endswith(f'.{caller}.filtered.vcf.gz') or fname.endswith(f'.{caller}.filtered.vcf'):
                            sample_name = fname.split(f'.{caller}.filtered.vcf')[0]
                            samples[sample_name] = {"caller": caller}
                            break
                        elif fname.endswith(f'.{caller}.vcf') or fname.endswith(f'.{caller}.vcf.gz'):
                            sample_name = fname.split(f'.{caller}.vcf')[0]
                            samples[sample_name] = {"caller": caller}
                            break

    print("Detected samples:", sorted(samples))

    achab_dir = os.path.join(mosaic_dir, "achab")
    achab_outdir = os.path.join(achab_dir, "CaptainAchab")
    os.makedirs(achab_outdir, exist_ok=True)

    if getattr(args, "hg38", False):
        print("HG38 mode enabled: using CaptainAchab HG38 template")

    # ---- Helper: check if at least one XLSX exists for a given sample
    def xlsx_present(sample: str) -> bool:
        """
        A sample is considered OK if at least one .xlsx exists under:
        achab/CaptainAchab/<sample*>/** (recursive).
        We test <sample>, <sample>_<sample>, and any directory starting with <sample>.
        """
        base = achab_outdir
        candidates = set()
        candidates.add(os.path.join(base, sample))
        candidates.add(os.path.join(base, f"{sample}_{sample}"))
        for d in glob.glob(os.path.join(base, f"{sample}*")):
            candidates.add(d)
        for d in candidates:
            if os.path.isdir(d):
                if glob.glob(os.path.join(d, "**", "*.xlsx"), recursive=True):
                    return True
        return False

    # ---- Helper: build CaptainAchab input JSON for a sample
    def achab_json(sample, caller):
        # Locate the sample directory under variant_calling/<caller>
        vc_dir = os.path.join(mosaic_dir, 'variant_calling', caller)
        sample_dirs = [d for d in os.listdir(vc_dir) if d == sample or d.startswith(sample + '-')]
        if not sample_dirs:
            error_and_exit(f"No directory found for sample '{sample}' in {vc_dir}")
        sample_dir = os.path.join(vc_dir, sorted(sample_dirs)[0])

        # Prefer filtered VCF; accept .vcf or .vcf.gz
        candidates = [
            os.path.join(sample_dir, f"{sample}.{caller}.filtered.vcf"),
            os.path.join(sample_dir, f"{sample}.{caller}.filtered.vcf.gz"),
            os.path.join(sample_dir, f"{sample}.{caller}.vcf"),
            os.path.join(sample_dir, f"{sample}.{caller}.vcf.gz"),
        ]
        vcf_path = next((p for p in candidates if os.path.isfile(p)), None)
        if not vcf_path:
            error_and_exit(f"No VCF found for '{sample}' in {sample_dir}")

        # Write JSON with correct sampleID, input VCF, and outDir
        json_out = os.path.join(achab_dir, f"{args.run_id}_{sample}_captainachab_inputs.json")

        with open(TEMPLATE_JSON_ACHAB_HG38 if getattr(args, "hg38", False) else TEMPLATE_JSON_CAPTAINACHAB) as jf:
            data_captain = json.load(jf)

        data_captain['captainAchab.sampleID'] = f"{sample}_{sample}"
        data_captain['captainAchab.inputVcf'] = vcf_path

        # Use a per-sample output directory so that each sample is stored in its own folder
        sample_outdir = os.path.join(achab_outdir, sample)
        os.makedirs(sample_outdir, exist_ok=True)
        data_captain['captainAchab.outDir'] = sample_outdir

        # Optional override for FASTA
        if getattr(args, "genomeref", None):
            data_captain['captainAchab.fastaGenome'] = os.path.abspath(args.genomeref)

        with open(json_out, 'w') as jf:
            json.dump(data_captain, jf, indent=2)
        print(f"✔ CaptainAchab JSON written for {sample}: {json_out}")
        print(f"  → outDir: {sample_outdir}")

    # ---- Helper: submit the job
    def achab_script(sample):
        json_in = os.path.join(achab_dir, f"{args.run_id}_{sample}_captainachab_inputs.json")
        log_file = os.path.join(achab_dir, f"{sample}_captainAchab.log")
        cmd = (
            f". {CONDA_SH} && "
            f"conda activate {CONDA_ENV_GATK} && "
            f"bash /path/to/softs/MobiDL/cww.sh --exec /path/to/softs/cromwell/cromwell.jar "
            f"--wdl /home/jcdelmas/ACHAB/MobiDL/captainAchab.wdl --input {json_in} "
            f"--option /path/to/softs/cromwell_conf/cromwell_option_nocaching.json "
            f"--conf /path/to/softs/cromwell_conf/SLURM_nodb_nocaching.conf "
            f"> {log_file} 2>&1"
        )
        subprocess.Popen(cmd, shell=True, executable='/bin/bash')

    # ---- Helper: wait until one sample in the batch finishes successfully (and has XLSX)
    def wait_sample(batch):
        print(f"Waiting for one of: {batch}")
        while True:
            for sample in list(batch):
                log = os.path.join(achab_dir, f"{sample}_captainAchab.log")
                if not os.path.isfile(log):
                    continue
                try:
                    with open(log, 'r') as fh:
                        lines = fh.read().splitlines()
                except Exception:
                    continue
                if not lines:
                    continue
                last = lines[-1]

                # explicit failure → relaunch
                if any('CromWrap version : 1.0.0 - ERROR' in l for l in lines) or any('failed' in l.lower() for l in lines):
                    print(f"✖ CaptainAchab error detected for {sample} → relaunching.")
                    try:
                        os.remove(log)
                    except FileNotFoundError:
                        pass
                    achab_json(sample, samples[sample].get("caller", callers[0]))
                    achab_script(sample)
                    continue

                # finished → also require XLSX presence
                if 'CromWrap version : 1.0.0' in last and 'Done' in last:
                    if xlsx_present(sample):
                        print(f"✔ Finished and XLSX present: {sample}")
                        return sample
                    else:
                        print(f"⚠ {sample} marked Done but no XLSX found → relaunching.")
                        try:
                            os.remove(log)
                        except FileNotFoundError:
                            pass
                        achab_json(sample, samples[sample].get("caller", callers[0]))
                        achab_script(sample)
                        continue
            time.sleep(180)

    print("\n=== Launching CaptainAchab workflow (with XLSX check) ===")

    # ---- Shortcut: if every sample already has XLSX, exit early
    missing = [s for s in sorted(samples) if not xlsx_present(s)]
    if not missing:
        print("✔ All samples already have .xlsx under achab/CaptainAchab/. Nothing to do.")
        return samples

    batch = []
    for sample in sorted(samples):
        log_file = os.path.join(achab_dir, f"{sample}_captainAchab.log")

        # If XLSX already present → skip relaunch entirely
        if xlsx_present(sample):
            print(f"→ {sample}: XLSX already present, skipping relaunch.")
            continue

        # Decide whether to relaunch
        should_rerun = True
        if os.path.isfile(log_file):
            with open(log_file, "r") as lf:
                lines = lf.read().splitlines()
                if lines:
                    last_line = lines[-1]
                    if "CromWrap version : 1.0.0" in last_line and "Done" in last_line and xlsx_present(sample):
                        print(f"✔ {sample}: log finished + XLSX present → no relaunch.")
                        should_rerun = False

        if should_rerun:
            if os.path.isfile(log_file):
                try:
                    os.remove(log_file)
                    print(f"Previous log removed for {sample}.")
                except FileNotFoundError:
                    pass
            achab_json(sample, samples[sample].get("caller", callers[0]))
            achab_script(sample)
            print(f"✔ {sample}: CaptainAchab workflow (re)launched (XLSX missing).")

        batch.append(sample)
        if len(batch) >= 12:
            done = wait_sample(batch)
            batch.remove(done)

    while batch:
        done = wait_sample(batch)
        batch.remove(done)

    print("✔ All CaptainAchab jobs finished and XLSX files are present.")
    return samples

