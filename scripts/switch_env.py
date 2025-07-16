import subprocess

def switch_env(CONDA_SH, CONDA_ENV_GATK):
    """
    Switch from the current Conda environment to the specified GATK environment.
    """
    print("\n=== Switching Conda environment from NF-core to gatk4.6Env ===")
    subprocess.run(f". {CONDA_SH} && conda deactivate", shell=True, executable='/bin/bash', check=True)
    print("✔ NF-core environment deactivated")
    subprocess.run(f". {CONDA_SH} && conda activate {CONDA_ENV_GATK}", shell=True, executable='/bin/bash', check=True)
    print("✔ gatk4.6Env environment activated")