# MobiCorail Pipeline Launcher

`MobiCorail_main.py` is a Python script designed to automate the preparation and execution of a Sarek NF-core analysis (mutect2 by default) followed by CaptainAchab post-processing in batch mode on an HPC cluster.
This script was developped by the Mobidic team (https://github.com/mobidic/).

```
    __________...----..____..-'``-..___
  ,'.                                  ```--.._
:                                             ``._
|                           --                    ``.
|                <o>   -.-      -.     -   -.        `.
:                     __           --            .     \
  `._____________     (  `.   -.-      --  -   .   `     \
     `-----------------\   \_.--------..__..--.._ `. `.   :
                        `--'                     `-._ .   |
                                                     `.`  |
                                                       \` |    
                                                        \ |
                                                        / \`.
                                                       /  _\-'
                                                      /_,'  
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣀⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⢷⣤⣿⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⢰⡗⠀⠀⢠⡀⣠⡄⠀⠈⣿⠀⠀⠀⢀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠸⢶⣤⣄⢿⡇⠀⠀⠈⣿⠏⠀⠀⠀⣿⡀⠀⣴⠟⠁⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠙⠻⣿⣦⡀⢸⡏⠀⠀⠀⠀⢹⣇⣼⣏⣀⣀⣠⣤⡦⠀⠀⠀⠀
⠀⠀⠀⢰⣶⡄⠀⠀⠘⢿⣿⣾⣧⠀⠀⠀⠀⣼⣿⠟⠉⠉⠉⢉⡀⠀⠀⠀⠀⠀
⠀⠘⠷⠶⢿⣿⡄⠀⠀⠀⠙⠿⣿⣦⣄⡀⣼⣿⠃⠀⠰⣦⣀⣸⡇⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠈⣿⣷⠀⠀⠀⢀⠀⠈⠛⠿⣿⣿⡏⠀⠀⠀⠈⣹⡟⠀⠀⣀⣤⣄⠀
⠀⠀⢠⡶⠟⠻⣿⣧⡀⣰⠏⠀⠀⠀⠀⢸⣿⡇⠀⣀⣠⣾⣯⣶⣶⣾⡏⠁⠀⠀
⠀⠀⠀⠀⠀⠀⠈⠻⣿⣿⣀⠀⠀⠀⠀⠸⣿⣷⣿⣿⣿⣯⣉⡉⠉⠙⢷⡄⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠈⠙⢿⣷⣦⣄⣠⣾⣿⠋⠀⠀⠀⠈⣩⡿⠷⣤⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠶⠶⣶⡶⠟⠛⠛⢿⣿⡿⠁⠀⠀⠀⠀⣰⡟⠁⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠹⠇⠀⠀⠀⣼⣿⠃⠀⠀⠀⠀⠀⠉⠁⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣿⣿⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠉⠉⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
```

---

## Table of Contents

1. [Features](#features)  
2. [Requirements](#requirements)  
3. [Installation](#installation)  
4. [Usage](#usage)  
5. [Arguments](#arguments)  
6. [Workflow Steps](#workflow-steps)  
7. [Logging](#logging)  
8. [Batch Processing Logic](#batch-processing-logic)  
9. [Cleanup](#cleanup)  
10. [Error Handling](#error-handling)  
11. [License & Author](#license--author)  

---

## Features

* Validates input directories, templates, Conda environments, and FASTQ/BAM-CRAM inputs
* Launches Sarek (Nextflow) with resume and optional custom config  
* Switches Conda environment and decompresses filtered VCFs (keeps `.vcf.gz`)  
* Submits CaptainAchab workflows in batches with log-based monitoring & auto-relaunch  
* Optional cleanup of intermediate files with caller-aware retention rules  
* Relocates outputs to the run directory with `rsync` while preserving the project folder name

---

## Requirements

* Python ≥ 3.9.17 with `openpyxl`  
* Nextflow ≥ 24.10.3 (avoid > 24.10.6 per nf-core advisory: https://nf-co.re/advisories/process-shell-configuration)  
* Conda with two environments:  
  * `NF-core` (compatible with **nf-core/sarek 3.5.1**)  
  * `gatk4.6Env` (for CaptainAchab prerequisites: https://github.com/mobidic/Captain-ACHAB)  
* Templates:  
  * CSV template for Sarek input  
  * JSON templates for Sarek (**HG19**, **HG38**, **UMI**) and CaptainAchab (**HG19**, **HG38**)  
* HPC cluster with SLURM  

---

## Installation

1. Clone or copy the script into your analysis directory.  
2. Ensure the paths to **MobiCorail_main.py**, **templates**, **configs**, **Conda**, **Nextflow**, **create_json_sarek.py**, **launch_nextflow_sarek.py** and **run_captainachab_workflow.py** are correctly set within the script.  
3. Make the script executable:  

   ```bash
   chmod +x MobiCorail_main.py
   ```

---

## Usage

Submit directly:

```bash
# Local invocation
python MobiCorail_main.py <run_subdir> <run_id> [--status <status>] [--cleanup]
```

FastQs mode:

```bash
# Example (standard launch : hg19 + input FastQs + cleanup)
python MobiCorail_Sarek.py 250520_NB009900_0101_XXXXXXXXXX MOS001_250520 --cleanup
```

```bash
# Example (custom launch : hg38 + input FastQs + germline callers + cleanup)
python MobiCorail_main.py 250520_NB009900_0101_XXXXXXXXXX MOS001_250520 --hg38 --status 0 --caller deepvariant,haplotypecaller --cleanup
```

```bash
# Example (custom launch : hg19 + custom input FastQs + custom output + cleanup)
python MobiCorail_main.py 250520_NB009900_0101_XXXXXXXXXX MOS001_250520 --sequencer_runs /data/fastqs --pathout /path/to/output --cleanup
```

```bash
# Example (custom launch : hg19 + custom config file + cleanup)
python MobiCorail_main.py 250520_NB009900_0101_XXXXXXXXXX MOS001_250520 --config /path/to/sarek.config --cleanup
```

```bash
# Example (custom launch : hg19 + custom config file + custom samples in fastqs dir + cleanup)
python MobiCorail_main.py 250520_NB009900_0101_XXXXXXXXXX MOS001_250520 --config /path/to/sarek.config --samples CSG1234,CAD6789 --cleanup
```

BAM/CRAM mode:

```bash
# Example (custom launch : hg38 + input bam directory + cleanup)
python MobiCorail_main.py 250520_NB009900_0101_XXXXXXXXXX MOS001_250520 --bam_dir /path/to/bam_directory --hg38 --cleanup
```

---

## Arguments

| Required              | Description                                                                                                 |
| --------------------- | ----------------------------------------------------------------------------------------------------------- |
| `run_subdir`          | Name of the run folder under `/path/to/NEXTSEQ/runs` (e.g., `250102_NBXXXXXX_0000_XXXXXXXXXX`).             |
| `run_id`              | Unique identifier for this analysis (e.g., `250102_UMAI_hg19`).                                             |

| Options               | Description                                                                                                 |
| --------------------- | ----------------------------------------------------------------------------------------------------------- |
| `--status`            | Value to write in the Sarek CSV status column (default: `1`).                                               |
| `--cleanup`           | Remove intermediates while keeping final outputs.                                                           |
| `--bam_dir`           | **Absolute** path with BAM/CRAM files to start at variant calling.                                          |
| `--hg38`              | Use HG38 templates (Sarek + CaptainAchab).                                                                  |
| `--umi`               | Use the **UMI** Sarek template (HG38) and add UMI read structure.                                           |
| `--bed`               | **Absolute** BED path for intervals.                                                                        |
| `--caller`            | Comma-separated callers (e.g. `mutect2,haplotypecaller,deepvariant`). Default `mutect2`. Tools: https://nf-co.re/sarek/3.5.1/parameters/#tools |
| `--samples`           | Comma-separated sample names to restrict analysis.                                                          |
| `--genomeref`         | **Absolute** FASTA path (overrides template).                                                               |
| `--sarekonly`         | Run Sarek only and exit.                                                                                    |
| `--sequencer_runs`    | **Absolute** base path to raw FastQs.                                                                       |
| `--pathout`           | **Absolute** base work directory for outputs (default `/scratch/tmp/`).                                     |
| `--config, -c`        | **Absolute** path to a custom Nextflow config for Sarek.                                                    |
| `--allelicbalance`    | Allelic balance range (e.g., `0.01,0.39`).                                                                  |
| `--version`, `-V`     | Print MobiCorail version and exit.                                                                          |

---

## Workflow Steps

1. **Initial Checks**: Verify directories, template files, Conda scripts and environments, and completeness of FASTQ pairs.
2. **CSV Generation**: Copy template CSV and append one line per sample.
3. **JSON Creation**: Load Sarek JSON template, update inputs and output directory, and save.
4. 4. **Nextflow Launch**: Activate `NF-core` env and run **nf-core/sarek 3.5.1** with `-resume` and `-ansi-log false` (optional custom `-c`).
5. **VCF Decompression**: Switch to `gatk4.6Env`, prefer `*.filtered.vcf.gz` (fallback `*.vcf.gz`), decompress to `.vcf` **without removing** `.vcf.gz`; skip if `achab/` already has outputs.
6. **CaptainAchab Submission**: Generate per-sample JSON; when `--hg38`, use the **HG38 CaptainAchab template**; submit via Cromwell in batches of 12.
7. **Batch Processing**: Monitor up to 12 concurrent jobs (configurable), retry on errors (up to 3 times), skip already finished.
8. **Optional Cleanup**: Preserve `multiqc/`; keep only `recalibrated` and `markduplicates` in preprocessing; in `variant_calling/<caller>/` retain final/filtered `.vcf.gz` (+ `.tbi`); remove stray `.vcf`; in `achab/CaptainAchab` keep only `*_MPA.vcf`.
9. **Rsync Synchronization**: `rsync` the working folder into the run directory **preserving the folder name** (e.g., `MobiCorail_{run_id}`) with safe deletion of the temporary source.

![MobiCorail Sarek Pipeline v0 0 1 (6)](https://github.com/user-attachments/assets/42332102-0bac-4e88-a005-6e129462aa2d)

---

## Logging

* All stdout and stderr are tee’d to a log file in the run directory: `<run_id>_MobiCorail.log`.
* Per-sample CaptainAchab logs are stored as `<sample>_captainAchab.log` in the `achab/` subdirectory.

---

## Batch Processing Logic

* **Batch size**: Default 12 concurrent CaptainAchab jobs.
* **Retry policy**: On detecting `ERROR` or `failed` in logs, delete old log and resubmit (up to 3 attempts per sample).
* **Skip logic**: If last line of log contains both `CromWrap version : 1.0.0` and `Done`, the sample is skipped and not resubmitted.
* **Drain phase**: After submission loop, monitor all remaining jobs, removing each from the batch upon successful completion.

---

## Cleanup

When `--cleanup` is specified, after all pipelines finish, the script:

* Deletes all subdirectories in `preprocessing/` except `recalibrated`.
* Removes `work/` and `reference/` directories under the output mosaic.
* In `variant_calling/mutect2/`, retains only `.filtered.vcf[.gz]` files per sample.

---

## Error Handling

* Fatal errors (missing files, JSON syntax errors, irrecoverable pipeline failures) call `sys.exit(1)` with a descriptive message.
* CaptainAchab workflows are retried on transient failures; persistent errors after 3 retries abort the entire script.

---

## License & Author

* **License**: GNU General Public License  
* **Author**: Jean-Charles Delmas ([jean-charles.delmas@chu-montpellier.fr](mailto:jean-charles.delmas@chu-montpellier.fr))
* **Contributor** : Félix Vandermeeren
* **Version**: 1.2.0
