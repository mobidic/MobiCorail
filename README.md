# MobiCorail Sarek Pipeline Launcher

`MobiCorail_Sarek.py` is a Python script designed to automate the preparation and execution of a Sarek NF-core analysis (mutect2) followed by CaptainAchab post-processing in batch mode on an HPC cluster.
This script was developped by the Mobidic team (https://github.com/mobidic/).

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

* Validates input directories, templates, Conda environments, and FASTQ files  
* Generates sample CSV and JSON parameter files for Sarek pipeline  
* Launches Sarek NF-core analysis with Nextflow  
* Switches Conda environment and gunzips filtered VCFs  
* Submits CaptainAchab workflows in configurable batch sizes with log-based retry logic  
* Optional cleanup of intermediate files, keeping only recalibrated CRAMs and filtered VCFs  

---

## Requirements

* Python >= 3.9.17 with openpyxl
* Nextflow >= 24.10.3 (but it isn't recommended to use a version above 24.10.6 : https://nf-co.re/advisories/process-shell-configuration)
* Conda with two environments:  
  * `NF-core` (for Sarek requirements : https://github.com/nf-core/sarek)  
  * `gatk_env` (for CaptainAchab requirements : https://github.com/mobidic/Captain-ACHAB)
* Templates:  
  * CSV template for Sarek input  
  * JSON templates for Sarek and CaptainAchab parameters  
* HPC cluster with SLURM  

---

## Installation

1. Clone or copy the script into your analysis directory.  
2. Ensure the paths to **templates**, **Conda**, **Nextflow**, **create_json_sarek.py**, **launch_nextflow_sarek.py** and **run_captainachab_workflow.py** are correctly set within the script.  
3. Make the script executable:  

   ```bash
   chmod +x MobiCorail_Sarek.py
   ```

---

## Usage

Submit directly:

```bash
# Local invocation
python MobiCorail_Sarek.py <run_subdir> <run_id> [--status <status>] [--cleanup]
```

Example:

```bash
python MobiCorail_Sarek.py 250520_NB009900_0101_XXXXXXXXXX MOS001_250520 --cleanup
```

---

## Arguments

| Required           | Description                                                                                                 |
| ------------------ | ----------------------------------------------------------------------------------------------------------- |
| `run_subdir`       | Name of the run folder under `/path/to/NEXTSEQ/runs` (e.g., `250102_NBXXXXXX_0000_XXXXXXXXXX`).             |
| `run_id`           | Unique identifier for this analysis (e.g., `250102_UMAI_hg19`).                                             |

| Options            | Description                                                                                                 |
| ------------------ | ----------------------------------------------------------------------------------------------------------- |
| `--status`         | Value to write in the Sarek CSV status column (default: `1`).                                               |
| `--cleanup`        | After successful run, remove intermediate files (keep only final outputs).                                  |
| `--bam_dir`        | Absolute path to a directory containing BAM/CRAM files. Starts directly at the variant calling step.        |
| `--hg38`           | Use HG38-specific paths and reference files.                                                                |
| `--bed`            | Absolute path to a BED file for restricting variant calling regions in the Sarek JSON.                      |
| `--caller`         | Comma-separated list of variant callers to use (e.g., `haplotypecaller,deepvariant`). Default is `mutect2`. The whole list is avalaible at : https://nf-co.re/sarek/3.5.0/parameters/#tools |
| `--samples`        | Comma-separated list of sample names to restrict analysis (e.g., `HG002-exomeTwist-full,CAD1234`).          |
| `--genomeref`      | Absolute path to a genome reference FASTA file (overrides default reference).                               |
| `--sarekonly`      | If specified, run only the Sarek pipeline and exit before post-processing.                                  |
| `--allelicbalance` | Allelic balance filter range as two floats separated by a comma (e.g., `0.01,0.39`).                        |

---

## Workflow Steps

1. **Initial Checks**: Verify directories, template files, Conda scripts and environments, and completeness of FASTQ pairs.
2. **CSV Generation**: Copy template CSV and append one line per sample.
3. **JSON Creation**: Load Sarek JSON template, update inputs and output directory, and save.
4. **Nextflow Launch**: Activate `NF-core` Conda env and run Sarek pipeline with `-resume`.
5. **VCF Decompression**: Switch to `gatk_env` env, gunzip filtered VCFs.
6. **CaptainAchab Submission**: For each sample, generate JSON and submit workflow via Cromwell in batches.
7. **Batch Processing**: Monitor up to 12 concurrent jobs (configurable), retry on errors (up to 3 times), skip already finished.
8. **Optional Cleanup**: Remove temporary directories and files, retaining recalibrated CRAMs, filtered VCFs, and final reports.
9. **Rsync Synchronization**: At the end of the workflow, the script uses `rsync` to synchronize the `Sarek_mosaique` directory into the run directory, ensuring all results are transferred and cleaning up temporary data.

![MobiCorail Sarek Pipeline v0 0 1 (6)](https://github.com/user-attachments/assets/42332102-0bac-4e88-a005-6e129462aa2d)

---

## Logging

* All stdout and stderr are tee’d to a log file in the run directory: `<run_id>_sarek_mosaic.log`.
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

For the moment, the --cleanup option don't work without mutect2 as a caller.
---

## Error Handling

* Fatal errors (missing files, JSON syntax errors, irrecoverable pipeline failures) call `sys.exit(1)` with a descriptive message.
* CaptainAchab workflows are retried on transient failures; persistent errors after 3 retries abort the entire script.

---

## License & Author

* **License**: GNU General Public License  
* **Author**: Jean-Charles Delmas ([jean-charles.delmas@chu-montpellier.fr](mailto:jean-charles.delmas@chu-montpellier.fr))  
* **Version**: 0.0.1
