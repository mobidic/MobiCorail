import os
import subprocess

def gunzip_filtered_vcfs(mosaic_dir, samples, error_and_exit):
    """
    Gunzip filtered VCF files for each sample under variant_calling/mutect2.
    """
    achab_dir = os.path.join(mosaic_dir, "achab")
    if os.path.isdir(achab_dir) and os.listdir(achab_dir):
        print("✔ Achab folder already exists and not empty : avoiding gunzip VCF files.")
        return

    print("\n=== Gunzipping filtered VCFs ===")
    vc2 = os.path.join(mosaic_dir, 'variant_calling', 'mutect2')
    gunzipped = []

    for sample in sorted(samples):
        found = False
        for root, dirs, files in os.walk(vc2):
            for fname in files:
                if (
                    fname.startswith(sample)
                    and fname.endswith('.mutect2.filtered.vcf.gz')
                ):
                    vcf_path = os.path.join(root, fname)
                    subprocess.run(f"gunzip -f {vcf_path}", shell=True, check=True)
                    gunzipped.append(sample)
                    found = True
                    break
            if not found:
                for fname in files:
                    if (
                        fname.startswith(sample)
                        and fname.endswith('.mutect2.vcf.gz')
                    ):
                        vcf_path = os.path.join(root, fname)
                        subprocess.run(f"gunzip -f {vcf_path}", shell=True, check=True)
                        gunzipped.append(sample)
                        found = True
                        break
            if found:
                break

        if not found:
            error_and_exit(f"Missing VCF for {sample}: no matching file found under {vc2}")
    print(f"✔ Gunzipped VCFs for: {', '.join(gunzipped)}")