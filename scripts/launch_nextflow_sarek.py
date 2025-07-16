import os
import subprocess

def launch_nextflow_sarek(mosaic_dir, json_path, CONDA_SH, CONDA_ENV_NF):
    """
    Launch the Nextflow Sarek pipeline using the provided JSON configuration.
    """
    achab_dir = os.path.join(mosaic_dir, "achab")
    if os.path.isdir(achab_dir) and os.listdir(achab_dir):
        print("✔ Achab folder already exists and not empty : avoiding Sarek's launch.")
        return

    print("\n=== Launching Nextflow Sarek Pipeline ===")
    os.chdir(mosaic_dir)
    cmd_nf = (
        f". {CONDA_SH} && conda activate {CONDA_ENV_NF} && "
        f"nextflow run /bioinfo/softs/nf-core/sarek/3_5_0/main.nf "
        f"-c /bioinfo/softs/nf-core/sarek/3_5_0/config_mobicorail/mobicorail_sarek.config "
        f"-resume -params-file {json_path} "
        f"--trim_fastq"
    )
    print(f"-> {cmd_nf}")
    subprocess.run(cmd_nf, shell=True, check=True, executable='/bin/bash')
    print("✔ Nextflow pipeline completed successfully.")