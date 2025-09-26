import os
import subprocess

def launch_nextflow_sarek(mosaic_dir, json_path, CONDA_SH, CONDA_ENV_NF, nf_config=None):
    """
    Launch the Nextflow Sarek pipeline using the provided JSON configuration.
    If nf_config is provided (path or argparse Namespace with .config), it replaces the default -c path.
    """
    # Minimal change: accept either a string path or an argparse Namespace (uses .config)
    nf_config = getattr(nf_config, "config", nf_config)

    achab_dir = os.path.join(mosaic_dir, "achab")
    if os.path.isdir(achab_dir) and os.listdir(achab_dir):
        print("✔ Achab folder already exists and not empty : avoiding Sarek's launch.")
        return

    print("\n=== Launching Nextflow Sarek Pipeline ===")
    os.chdir(mosaic_dir)

    # Use user-provided config if given; otherwise keep the default config path
    config_opt = (
        f"-c {nf_config} "
        if nf_config
        else "-c /path/to/mobicorail_sarek.config "
    )

    cmd_nf = (
        f". {CONDA_SH} && conda activate {CONDA_ENV_NF} && "
        f"nextflow run /path/to/nf-core/sarek/3_5_1/main.nf "
        f"{config_opt}"
        f"-resume -params-file {json_path} "
        f"-ansi-log false "
    )
    print(f"-> {cmd_nf}")
    subprocess.run(cmd_nf, shell=True, check=True, executable='/bin/bash')
    print("✔ Nextflow pipeline completed successfully.")
