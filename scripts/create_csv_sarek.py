import os
import csv
import shutil

def create_csv_sarek(samples, mosaic_dir, args, TEMPLATE_CSV):
    """
    Create the Sarek CSV file from the template and populate it based on sample information.

    Behavior:
      - FASTQ mode (when args.bam_dir is not set):
          * Do not touch the template header.
          * Append rows with lane and R1/R2 as originally implemented.
      - Alignment mode (when args.bam_dir is set):
          * Detect a single format across all inputs (either BAM or CRAM). Mixed formats raise an error.
          * Use NO 'lane' column for alignments.
          * Headers:
              - CRAM: patient,sex,status,sample,cram,crai
              - BAM : patient,sex,status,sample,bam,bai
          * 'sex' is always written as 'NA' (not used downstream here).
          * Index path is auto-guessed (.bai or .crai), preferring "<file>.<ext>.<idx>" if it exists.
    """
    print("\n=== Creating CSV ===")
    out_csv = os.path.join(mosaic_dir, f"{args.run_id}_sarek.csv")

    # Start from the provided template to preserve the FASTQ header when in FASTQ mode
    shutil.copy(TEMPLATE_CSV, out_csv)
    print(f"✔ Copied template CSV to: {out_csv}")

    # --- Alignment mode: determine format and overwrite header accordingly
    if args.bam_dir:
        # Collect all alignment file extensions to ensure they are uniform
        exts = {os.path.splitext(samples[sm]['bam'])[1].lower() for sm in samples}
        if exts == {'.cram'}:
            is_cram = True
        elif exts == {'.bam'}:
            is_cram = False
        else:
            # Mixed BAM/CRAM is not supported in a single CSV/run
            raise ValueError(f"Mixed alignment formats detected in --bam_dir: {exts}. "
                             "Please separate BAM and CRAM into distinct runs.")

        # Read the template and replace only the header line
        with open(out_csv, 'r') as f:
            lines = f.readlines()

        if is_cram:
            # CRAM header: no 'lane', includes 'sex'
            lines[0] = 'patient,sex,status,sample,cram,crai\n'
        else:
            # BAM header aligned to CRAM model: no 'lane', includes 'sex'
            lines[0] = 'patient,sex,status,sample,bam,bai\n'

        with open(out_csv, 'w') as f:
            f.writelines(lines)

    # --- Append sample rows
    with open(out_csv, 'a', newline='') as outf:
        writer = csv.writer(outf)
        for sample in sorted(samples):
            info = samples[sample]

            if args.bam_dir:
                # Alignment mode (either BAM or CRAM)
                aln_path = info['bam']  # may point to a .bam or .cram

                if is_cram:
                    # CRAM row: sex=NA, no lane, write cram+crai
                    crai_path = (aln_path + '.crai'
                                 if os.path.exists(aln_path + '.crai')
                                 else aln_path.replace('.cram', '.crai'))
                    writer.writerow([sample, 'NA', args.status, sample, aln_path, crai_path])
                else:
                    # BAM row: sex=NA, no lane, write bam+bai
                    bai_path = (aln_path + '.bai'
                                if os.path.exists(aln_path + '.bai')
                                else aln_path.replace('.bam', '.bai'))
                    writer.writerow([sample, 'NA', args.status, sample, aln_path, bai_path])

            else:
                # FASTQ mode: preserve original behavior & header from the template
                # Assumes template header includes lane and R1/R2 (or equivalent)
                writer.writerow([sample, args.status, sample, 1, info['R1'], info['R2']])

    return out_csv
