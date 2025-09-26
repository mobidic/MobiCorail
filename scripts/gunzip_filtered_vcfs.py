import os
import gzip
import shutil

def gunzip_filtered_vcfs(mosaic_dir, samples, error_and_exit, callers=None):
    """
    Decompress .vcf.gz files to .vcf for each sample under variant_calling/<caller>.
    Keeps the original .vcf.gz. Produces no VCF content on stdout.

    Resolution order per sample:
      1) <sample>.*.<caller>.filtered.vcf.gz
      2) <sample>.*.<caller>.vcf.gz (only if no filtered file was found)
    """
    # Normalize callers into a lowercase list
    if not callers:
        callers = ["mutect2"]
    elif isinstance(callers, str):
        callers = [c.strip().lower() for c in callers.split(",") if c.strip()]
    else:
        callers = [str(c).strip().lower() for c in callers if str(c).strip()]

    # If CaptainAchab outputs already exist, skip gunzip
    achab_dir = os.path.join(mosaic_dir, "achab")
    if os.path.isdir(achab_dir) and os.listdir(achab_dir):
        print("✔ 'achab' directory already exists and is not empty: skipping VCF gunzip.")
        return

    print("\n=== Gunzipping filtered VCFs (keep .vcf.gz) ===")

    for caller in callers:
        vc_base = os.path.join(mosaic_dir, "variant_calling", caller)
        if not os.path.isdir(vc_base):
            error_and_exit(f"Caller directory not found: {vc_base}")

        gunzipped = []

        for sample in sorted(samples):
            found = False

            # Walk the caller directory looking for the appropriate VCFs
            for root, _, files in os.walk(vc_base):
                # Prefer filtered; fall back to unfiltered
                for suffix in (f".{caller}.filtered.vcf.gz", f".{caller}.vcf.gz"):
                    match = next((fn for fn in files if fn.startswith(sample) and fn.endswith(suffix)), None)
                    if match:
                        src_gz = os.path.join(root, match)
                        dst_vcf = src_gz[:-3]  # strip only the trailing ".gz" -> leaves ".vcf"

                        # Only (re)write if missing or empty
                        if not os.path.exists(dst_vcf) or os.path.getsize(dst_vcf) == 0:
                            try:
                                with gzip.open(src_gz, "rb") as fin, open(dst_vcf, "wb") as fout:
                                    shutil.copyfileobj(fin, fout)
                            except Exception as e:
                                error_and_exit(f"Failed to gunzip '{src_gz}': {e}")

                        gunzipped.append(sample)
                        found = True
                        break  # stop checking other suffixes for this sample

                if found:
                    break  # stop walking deeper for this sample

            if not found:
                error_and_exit(f"Missing VCF for {sample}: no matching file found under {vc_base}")

        if gunzipped:
            print(f"✔ Gunzipped VCFs for {caller}: {', '.join(gunzipped)}")
