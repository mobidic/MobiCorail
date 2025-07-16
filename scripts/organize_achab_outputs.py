import os
import shutil
from collections import defaultdict

def organize_achab_outputs(mosaic_dir, sample_names):
    """
    Organizes CaptainAchab outputs:
    - Recursively finds all files under mosaic_dir/achab whose filenames contain a sample name anywhere.
    - Moves these files into mosaic_dir/achab/CaptainAchab/<sample>/
    - Prints a single summary per sample listing all files moved for that sample.
    - Cleans up empty directories (including inside CaptainAchab).
    """
    achab_dir = os.path.join(mosaic_dir, "achab")
    captainachab_dir = os.path.join(achab_dir, "CaptainAchab")
    files_to_move = []
    moved_files_by_sample = defaultdict(list)

    # Recursively traverse all files under achab/
    for root, dirs, files in os.walk(achab_dir):
        for fname in files:
            matched_sample = None
            for sample in sample_names:
                if sample in fname:
                    matched_sample = sample
                    break
            if matched_sample:
                src = os.path.join(root, fname)
                dst_dir = os.path.join(captainachab_dir, matched_sample)
                dst = os.path.join(dst_dir, fname)
                files_to_move.append((src, dst_dir, dst, matched_sample))

    # Move all identified files to the appropriate sample directory
    for src, dst_dir, dst, sample in files_to_move:
        os.makedirs(dst_dir, exist_ok=True)
        if os.path.abspath(src) != os.path.abspath(dst):
            shutil.move(src, dst)
        moved_files_by_sample[sample].append(os.path.relpath(dst, mosaic_dir))

    # Print summary per sample
    if not moved_files_by_sample:
        print("No files were found containing any sample name under achab/. Check your sample names and directory content.")
    else:
        for sample, files in sorted(moved_files_by_sample.items()):
            print(f"Sample '{sample}': {len(files)} files moved:")
            for f in sorted(files):
                print(f"  - {f}")

    # Remove empty directories, including inside CaptainAchab
    for root, dirs, files in os.walk(achab_dir, topdown=False):
        if not dirs and not files and os.path.basename(root) != 'achab':
            try:
                os.rmdir(root)
            except Exception:
                pass

    print("=== Organization completed ===")