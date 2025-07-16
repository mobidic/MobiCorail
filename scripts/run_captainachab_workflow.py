import os
import json
import subprocess
import time

def run_captainachab_workflow(mosaic_dir, args, TEMPLATE_JSON_CAPTAINACHAB, CONDA_SH, CONDA_ENV_GATK, error_and_exit):
    vc2 = os.path.join(mosaic_dir, 'variant_calling', 'mutect2')
    samples = {}
    for subdir in os.listdir(vc2):
        full_path = os.path.join(vc2, subdir)
        if os.path.isdir(full_path):
            for fname in os.listdir(full_path):
                if fname.endswith('.mutect2.filtered.vcf.gz') or fname.endswith('.mutect2.filtered.vcf'):
                    sample_name = fname.split('.mutect2.filtered.vcf')[0]
                    samples[sample_name] = {}
                    break
                elif fname.endswith('.mutect2.vcf') or fname.endswith('.mutect2.vcf.gz'):
                    sample_name = fname.split('.mutect2.vcf')[0]
                    samples[sample_name] = {}
                    break

    achab_dir = os.path.join(mosaic_dir, "achab")
    if os.path.isdir(achab_dir) and os.listdir(achab_dir):
        print("✔ Achab folder already exists and not empty : skipping CaptainAchab's launch.")
        return samples

    print("\n=== Launching CaptainAchab Workflow ===")
    os.makedirs(achab_dir, exist_ok=True)
    print(f"✔ Achab directory ready: {achab_dir}")
    if args.hg38:
        print("HG38 option activated : pathways modified for hg38 analysis")

    def achab_json(sample):
        sample_dirs = [d for d in os.listdir(vc2) if d == sample or d.startswith(sample + '-')]
        if not sample_dirs:
            error_and_exit(f"No directory found for sample {sample} in {vc2}")
        sample_dir = os.path.join(vc2, sorted(sample_dirs)[0])
        filtered_vcf = os.path.join(sample_dir, f"{sample}.mutect2.filtered.vcf")
        unfiltered_vcf = os.path.join(sample_dir, f"{sample}.mutect2.vcf")
        if os.path.isfile(filtered_vcf):
            vcf_path = filtered_vcf
        elif os.path.isfile(unfiltered_vcf):
            vcf_path = unfiltered_vcf
        else:
            error_and_exit(f"No VCF file found for {sample} in {sample_dir}")
        json_out = os.path.join(achab_dir, f"{args.run_id}_{sample}_captainachab_inputs.json")
        achab_outdir = os.path.join(mosaic_dir, "achab", "CaptainAchab")
        os.makedirs(achab_dir, exist_ok=True)
        with open(TEMPLATE_JSON_CAPTAINACHAB) as jf:
            data_captain = json.load(jf)
        data_captain['captainAchab.sampleID'] = f"{sample}_{sample}"
        data_captain['captainAchab.inputVcf'] = vcf_path
        data_captain['captainAchab.outDir'] = achab_outdir
        if args.hg38:
            data_captain['captainAchab.fastaGenome'] = "/mnt/chu-ngs/refData/genome/hg38/hg38.fa"
            data_captain['captainAchab.genome'] = "hg38"
            data_captain['captainAchab.customVCF'] = "/bioinfo/refData/annotations/LED/LED4ACHAB_hg38_last.vcf"
            data_captain['captainAchab.annovarForMpa.GnomadExome'] = "gnomad41_exome"
            data_captain['captainAchab.annovarForMpa.GnomadGenome'] = "gnomad41_genome"
        if args.genomeref:
            data_captain['captainAchab.fastaGenome'] = os.path.abspath(args.genomeref)
        with open(json_out, 'w') as jf:
            json.dump(data_captain, jf, indent=2)
        print(f"✔ Achab JSON written for sample {sample}: {json_out}")

    def achab_script(sample):
        json_in = os.path.join(achab_dir, f"{args.run_id}_{sample}_captainachab_inputs.json")
        log_file = os.path.join(achab_dir, f"{sample}_captainAchab.log")
        cmd = (
            f". {CONDA_SH} && "
            f"conda activate {CONDA_ENV_GATK} && "
            f"bash /bioinfo/softs/MobiDL/cww.sh --exec /bioinfo/softs/cromwell/cromwell.jar "
            f"--wdl /home/jcdelmas/ACHAB/MobiDL/captainAchab.wdl --input {json_in} "
            f"--option /bioinfo/softs/cromwell_conf/cromwell_option_nocaching.json "
            f"--conf /bioinfo/softs/cromwell_conf/SLURM_nodb_nocaching.conf "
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
                if 'CromWrap version : 1.0.0 - ERROR' in lines or any('failed' in l.lower() for l in lines):
                    print(f"CaptainAchab error detected for {sample}, deleting log and relaunching.")
                    os.remove(log)
                    achab_json(sample)
                    achab_script(sample)
                    continue
                if 'CromWrap version : 1.0.0' in last and 'Done' in last:
                    print(f"Sample finished: {sample}, removing from the batch.")
                    return sample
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
                        should_rerun = False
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
    return samples
