import os
import shutil

def cleanup(mosaic_dir, sample_names, callers=None, sarekonly=False):
    print("\n=== Cleaning up MobiCorail temp files and repos ===")

    # Helper: skip any path that is inside a "multiqc" directory (case-insensitive)
    def _under_multiqc(path: str) -> bool:
        parts = [p.lower() for p in os.path.normpath(path).split(os.sep)]
        return "multiqc" in parts

    # Normalize callers
    if not callers:
        callers = ["mutect2"]
    elif isinstance(callers, str):
        callers = [c.strip().lower() for c in callers.split(",") if c.strip()]
    else:
        callers = [str(c).strip().lower() for c in callers if str(c).strip()]

    # Rule: skip touching variant_calling/ iff sarekonly=True AND no allowed callers present
    _allowed_callers = {"mutect2", "haplotypecaller", "deepvariant"}
    skip_variant_calling = bool(sarekonly and not any(c in _allowed_callers for c in callers))

    # Preprocessing: keep only 'recalibrated' and 'markduplicates'
    prep_dir = os.path.join(mosaic_dir, "preprocessing")
    if os.path.isdir(prep_dir) and not _under_multiqc(prep_dir):
        print("Cleaning preprocessing directory...")
        for entry in os.listdir(prep_dir):
            entry_path = os.path.join(prep_dir, entry)
            if _under_multiqc(entry_path):
                continue
            if entry not in ("recalibrated", "markduplicates"):
                shutil.rmtree(entry_path, ignore_errors=True)
                print(f"✔ Removed preprocessing subdir: {entry}")

    # Remove heavy/temporary roots
    for d in ("work", "reference"):
        dpath = os.path.join(mosaic_dir, d)
        if os.path.isdir(dpath) and not _under_multiqc(dpath):
            shutil.rmtree(dpath, ignore_errors=True)
            print(f"✔ Removed {d} directory")

    # Variant calling cleanup (skip according to the rule)
    if skip_variant_calling:
        print("✔ --sarekonly set AND callers not in {mutect2,haplotypecaller,deepvariant}: skipping variant_calling/ cleanup")
    else:
        for caller in callers:
            vc_base = os.path.join(mosaic_dir, "variant_calling", caller)
            vcf_removed = []
            skip_cleanup = True

            if os.path.isdir(vc_base) and not _under_multiqc(vc_base):
                print(f"Checking variant_calling/{caller} contents before cleanup...")
                for sample in sample_names:
                    sample_dir = os.path.join(vc_base, sample)
                    if not os.path.isdir(sample_dir) or _under_multiqc(sample_dir):
                        continue
                    for fname in os.listdir(sample_dir):
                        fpath = os.path.join(sample_dir, fname)
                        if _under_multiqc(fpath):
                            continue

                        if caller == "haplotypecaller":
                            if fname.endswith(".vcf.gz.tbi"):
                                base = fname[:-4]
                                allowed = (".filtered." in base and base.endswith(".vcf.gz"))
                            else:
                                allowed = (".filtered." in fname and fname.endswith(".vcf.gz"))
                        else:
                            is_final_vcfgz = (fname == f"{sample}.{caller}.vcf.gz")
                            is_filtered_vcfgz = (".filtered." in fname and fname.endswith(".vcf.gz"))
                            if fname.endswith(".vcf.gz.tbi"):
                                base = fname[:-4]
                                allowed = (
                                    base == f"{sample}.{caller}.vcf.gz"
                                    or (".filtered." in base and base.endswith(".vcf.gz"))
                                )
                            else:
                                allowed = is_final_vcfgz or is_filtered_vcfgz

                        if not allowed:
                            skip_cleanup = False
                            break
                    if not skip_cleanup:
                        break

            if skip_cleanup and os.path.isdir(os.path.join(mosaic_dir, "variant_calling", caller)):
                print(f"✔ All samples already clean. Skipping cleanup for variant_calling/{caller}.")
            elif os.path.isdir(os.path.join(mosaic_dir, "variant_calling", caller)):
                print(f"Cleaning variant_calling/{caller} directories...")
                for sample in sample_names:
                    sample_dir = os.path.join(vc_base, sample)
                    if not os.path.isdir(sample_dir) or _under_multiqc(sample_dir):
                        continue
                    for fname in os.listdir(sample_dir):
                        fpath = os.path.join(sample_dir, fname)
                        if _under_multiqc(fpath):
                            continue

                        if caller == "haplotypecaller":
                            if fname.endswith(".vcf.gz.tbi"):
                                base = fname[:-4]
                                allowed = (".filtered." in base and base.endswith(".vcf.gz"))
                            else:
                                allowed = (".filtered." in fname and fname.endswith(".vcf.gz"))
                        else:
                            is_final_vcfgz = (fname == f"{sample}.{caller}.vcf.gz")
                            is_filtered_vcfgz = (".filtered." in fname and fname.endswith(".vcf.gz"))
                            if fname.endswith(".vcf.gz.tbi"):
                                base = fname[:-4]
                                allowed = (
                                    base == f"{sample}.{caller}.vcf.gz"
                                    or (".filtered." in base and base.endswith(".vcf.gz"))
                                )
                            else:
                                allowed = is_final_vcfgz or is_filtered_vcfgz

                        if allowed:
                            continue

                        if os.path.isdir(fpath):
                            shutil.rmtree(fpath, ignore_errors=True)
                        else:
                            try:
                                os.remove(fpath)
                            except FileNotFoundError:
                                pass
                        vcf_removed.append(f"{sample}/{fname}")

                if vcf_removed:
                    print(f"✔ Removed intermediates in variant_calling/{caller}: {', '.join(vcf_removed)}")

    # Cromwell cleanup
    for cromwell_dir in ("cromwell-executions", "cromwell-workflow-logs"):
        full_path = os.path.join(mosaic_dir, cromwell_dir)
        if os.path.isdir(full_path) and not _under_multiqc(full_path):
            print("Cleaning cromwell directories...")
            shutil.rmtree(full_path, ignore_errors=True)
            print(f"✔ Removed {cromwell_dir} directory")

    # CaptainAchab: keep only *_MPA.vcf; remove other .vcf duplicates
    achab_captainachab_dir = os.path.join(mosaic_dir, "achab", "CaptainAchab")
    vcf_removed = []
    if os.path.isdir(achab_captainachab_dir) and not _under_multiqc(achab_captainachab_dir):
        print("Cleaning duplicated VCF files in achab/CaptainAchab...")
        for f in [f for f in os.listdir(achab_captainachab_dir) if f.endswith(".vcf")]:
            fpath = os.path.join(achab_captainachab_dir, f)
            if _under_multiqc(fpath):
                continue
            if not f.endswith("_MPA.vcf"):
                os.remove(fpath)
                vcf_removed.append(f)
        if vcf_removed:
            print(f"✔ Removed duplicated VCF files in achab/CaptainAchab: {', '.join(vcf_removed)}")

    # .nextflow folder
    nextflow_dir = os.path.join(mosaic_dir, ".nextflow")
    if os.path.isdir(nextflow_dir) and not _under_multiqc(nextflow_dir):
        try:
            shutil.rmtree(nextflow_dir)
            print(f"✔ Removed directory: {nextflow_dir}")
        except Exception as e:
            print(f"Failed to remove {nextflow_dir}: {e}")

    # Final sweep under variant_calling (skip according to the rule)
    if skip_variant_calling:
        print("✔ --sarekonly + non-{mutect2,haplotypecaller,deepvariant}: skipping final sweep in variant_calling/")
    else:
        final_removed = []
        vc_root = os.path.join(mosaic_dir, "variant_calling")
        if os.path.isdir(vc_root):
            for root, _, files in os.walk(vc_root):
                if _under_multiqc(root):
                    continue
                for fname in files:
                    if not fname.endswith(".vcf"):
                        continue
                    fpath = os.path.join(root, fname)
                    if _under_multiqc(fpath):
                        continue
                    try:
                        os.remove(fpath)
                        final_removed.append(os.path.join(os.path.basename(os.path.dirname(root)),
                                                          os.path.basename(root), fname))
                    except FileNotFoundError:
                        pass
        if final_removed:
            print(f"✔ Final sweep: removed plain VCFs: {', '.join(final_removed)}")

    print("=== Cleanup completed ===")
