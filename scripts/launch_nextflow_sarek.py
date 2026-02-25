# scripts/launch_nextflow_sarek.py

import os
import subprocess
from pathlib import Path
from typing import Optional, Union


def launch_nextflow_sarek(
    mosaic_dir: Union[str, Path],
    json_path: Union[str, Path],
    CONDA_SH: Union[str, Path],
    CONDA_ENV_NF: Union[str, Path],
    nf_config: Optional[Union[str, Path, object]] = None,
    main_nf: str = "/path/to/softs/nf-core/sarek/3_5_1/main.nf",
    default_config: str = "/path/to/softs/nf-core/sarek/3_5_1/config_mobicorail/mobicorail_sarek.config",
) -> None:
    """
    Launch the nf-core/sarek pipeline for a run.

    Hard stop rule:
      - If `<mosaic_dir>/achab` already exists (directory or symlink, empty or not),
        Sarek is skipped entirely. This prevents re-running Sarek once Achab work
        has started or the folder has been created by any upstream step.

    Parameters
    ----------
    mosaic_dir : str | Path
        Base workspace created for the run (e.g., .../MobiCorail_<run_id>).
    json_path : str | Path
        Path to the Sarek params JSON file.
    CONDA_SH : str | Path
        Absolute path to the conda activation script (e.g., /path/to/conda/etc/profile.d/conda.sh).
    CONDA_ENV_NF : str | Path
        Name or absolute path of the Nextflow conda environment.
    nf_config : str | Path | argparse.Namespace | None
        Optional Nextflow config. If an argparse Namespace is provided, its `.config`
        attribute is used. If None, `default_config` is used.
    main_nf : str
        Path to Sarek's main.nf.
    default_config : str
        Path to the default MobicoRail Sarek config.

    Raises
    ------
    FileNotFoundError
        If required paths do not exist.
    RuntimeError
        If the Nextflow command fails.
    """

    # Normalize paths
    mosaic_dir = Path(mosaic_dir)
    json_path = Path(json_path)
    CONDA_SH = Path(CONDA_SH)

    # Accept either a string path or an argparse Namespace with `.config`
    nf_config = getattr(nf_config, "config", nf_config)

    # Validate basics
    if not mosaic_dir.is_dir():
        raise FileNotFoundError(f"mosaic_dir does not exist: {mosaic_dir}")
    if not json_path.is_file():
        raise FileNotFoundError(f"Sarek params JSON not found: {json_path}")
    if not CONDA_SH.is_file():
        raise FileNotFoundError(f"Conda activation script not found: {CONDA_SH}")

    # Skip guard: as soon as <mosaic_dir>/achab exists, do NOT run Sarek
    achab_dir = mosaic_dir / "achab"
    if achab_dir.is_dir() or achab_dir.is_symlink():
        print(f"✔ 'achab' directory already present at: {achab_dir}")
        print("✔ Skipping Sarek.")
        return

    # Optional: also skip if someone already created the nested CaptainAchab folder elsewhere
    alt_captain = mosaic_dir / "CaptainAchab"
    nested_captain = achab_dir / "CaptainAchab"
    if alt_captain.is_dir() or nested_captain.is_dir():
        print(f"✔ CaptainAchab output detected ({alt_captain if alt_captain.is_dir() else nested_captain}).")
        print("✔ Skipping Sarek.")
        return

    # Resolve config option
    if nf_config:
        cfg_path = Path(nf_config)
        if not cfg_path.is_absolute():
            raise ValueError("--config must be an absolute path.")
        if not cfg_path.is_file():
            raise FileNotFoundError(f"Nextflow config file not found: {cfg_path}")
        config_opt = f"-c {cfg_path} "
    else:
        config_opt = f"-c {default_config} "

    # Build command
    cmd_nf = (
        f". {CONDA_SH} && "
        f"conda activate {CONDA_ENV_NF} && "
        f"nextflow run {main_nf} "
        f"{config_opt}"
        f"-resume -params-file {json_path} "
        f"-ansi-log false "
        f"-w {mosaic_dir}/work/."
    )

    print("\n=== Launching Nextflow Sarek Pipeline ===")
    print(f"Working dir     : {mosaic_dir}")
    print(f"Params JSON     : {json_path}")
    print(f"Nextflow script : {main_nf}")
    print(f"Config          : {config_opt.strip()}")
    print(f"-> {cmd_nf}")

    try:
        # Use bash to ensure `conda activate` works
        subprocess.run(cmd_nf, shell=True, check=True, executable="/bin/bash")
        print("✔ Nextflow pipeline completed successfully.")
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"Nextflow failed with exit code {e.returncode}") from e

