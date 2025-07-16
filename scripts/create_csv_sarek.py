import os
import csv
import shutil

def create_csv_sarek(samples, mosaic_dir, args, TEMPLATE_CSV):
    """
    Create the Sarek CSV file from the template and populate it based on sample information.
    """
    print("\n=== Creating CSV ===")
    out_csv = os.path.join(mosaic_dir, f"{args.run_id}_sarek.csv")
    shutil.copy(TEMPLATE_CSV, out_csv)
    print(f"✔ Copied template CSV to: {out_csv}")

    # Modify header if BAM mode
    if args.bam_dir:
        with open(out_csv, 'r') as f:
            lines = f.readlines()
        lines[0] = 'patient,status,sample,lane,bam,bai\n'
        with open(out_csv, 'w') as f:
            f.writelines(lines)

    # Append sample rows
    with open(out_csv, 'a', newline='') as outf:
        writer = csv.writer(outf)
        for sample in sorted(samples):
            info = samples[sample]
            if args.bam_dir:
                bam_path = info['bam']
                bai_path = bam_path.replace('.bam', '.bai')
                writer.writerow([sample, args.status, sample, 1, bam_path, bai_path])
            else:
                writer.writerow([sample, args.status, sample, 1, info['R1'], info['R2']])
    return out_csv