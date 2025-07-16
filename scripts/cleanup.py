import os
import shutil

def cleanup(mosaic_dir, sample_names):
    print("\n=== Cleaning up MobiCorail_Sarek ===")

    # Preprocessing: keep only 'recalibrated'
    prep_dir = os.path.join(mosaic_dir, "preprocessing")
    if os.path.isdir(prep_dir):
        print("Cleaning preprocessing directory...")
        for entry in os.listdir(prep_dir):
            if entry != "recalibrated":
                shutil.rmtree(os.path.join(prep_dir, entry), ignore_errors=True)
                print(f"✔ Removed preprocessing subdir: {entry}")

    # Remove work and reference
    for d in ('work', 'reference'):
        dpath = os.path.join(mosaic_dir, d)
        if os.path.isdir(dpath):
            shutil.rmtree(dpath, ignore_errors=True)
            print(f"✔ Removed {d} directory")

    # Variant calling cleanup
    vc_base = os.path.join(mosaic_dir, "variant_calling", "mutect2")
    vcf_mutect2_removed = []
    skip_cleanup = True
    if os.path.isdir(vc_base):
        print("Checking if all samples contain only filtered VCFs...")
        for sample in sample_names:
            sample_dir = os.path.join(vc_base, sample)
            if os.path.isdir(sample_dir):
                for fname in os.listdir(sample_dir):
                    if not (fname.endswith('.filtered.vcf') or fname.endswith('.filtered.vcf.gz')):
                        skip_cleanup = False
                        break
            if not skip_cleanup:
                break

        if skip_cleanup:
            print("✔ All samples contain only filtered VCFs. Skipping cleanup for variant_calling/mutect2.")
        else:
            print("Cleaning variant_calling/mutect2 directories...")
            for sample in sample_names:
                sample_dir = os.path.join(vc_base, sample)
                if os.path.isdir(sample_dir):
                    for fname in os.listdir(sample_dir):
                        if fname.endswith('.filtered.vcf') or fname.endswith('.filtered.vcf.gz') or \
                           fname == f"{sample}.mutect2.vcf" or fname == f"{sample}.mutect2.vcf.gz":
                            continue  # Keep only filtered VCFs
                        path = os.path.join(sample_dir, fname)
                        if os.path.isdir(path):
                            shutil.rmtree(path, ignore_errors=True)
                        else:
                            os.remove(path)
                        vcf_mutect2_removed.append(f"{sample}/{fname}")
            if vcf_mutect2_removed:
                print(f"✔ Removed intermediate in variant_calling/mutect2: {', '.join(vcf_mutect2_removed)}")

    # Cromwell cleanup
    for cromwell_dir in ["cromwell-executions", "cromwell-workflow-logs"]:
        full_path = os.path.join(mosaic_dir, cromwell_dir)
        if os.path.isdir(full_path):
            print("Cleaning cromwell directories...")
            shutil.rmtree(full_path, ignore_errors=True)
            print(f"✔ Removed {cromwell_dir} directory")

    # Cleanup Achab dir by removing duplicated VCF files
    achab_captainachab_dir = os.path.join(mosaic_dir, "achab", "CaptainAchab")
    vcf_removed = []
    if os.path.isdir(achab_captainachab_dir):
        print("Cleaning duplicated VCF files in achab/CaptainAchab...")
        vcf_files = [f for f in os.listdir(achab_captainachab_dir) if f.endswith(".vcf")]
        for f in vcf_files:
            os.remove(os.path.join(achab_captainachab_dir, f))
            vcf_removed.append(f)
        if vcf_removed:
            print(f"✔ Removed duplicated VCF files in achab/CaptainAchab: {', '.join(vcf_removed)}")

    # Cleanup .nextflow folder
    nextflow_dir = os.path.join(mosaic_dir, ".nextflow")
    if os.path.isdir(nextflow_dir):
        try:
            shutil.rmtree(nextflow_dir)
            print(f"✔ Removed directory: {nextflow_dir}")
        except Exception as e:
            print(f"Failed to remove {nextflow_dir}: {e}")

    print("=== Cleanup completed ===")
