import os
import shutil
import subprocess
import time
import sys

def move_inside_run_dir(run_dir, mosaic_dir, max_rsync_attempts=5):
    """
    Synchronize 'mosaic_dir' into 'run_dir' using the SAME folder name as the source
    (e.g., MobiCorail_{run_id}), skipping 'fastqs_symlink'.
    Once transfer is complete, try to remove the source 'mosaic_dir'.
    If deletion fails because the directory is not empty, rerun rsync for any remaining
    files and retry removal (up to max_rsync_attempts).
    """
    # Destination name = basename of mosaic_dir, e.g. "MobiCorail_{run_id}"
    dest_name = os.path.basename(os.path.normpath(mosaic_dir))
    destination = os.path.join(run_dir, dest_name)

    # Safety guard: avoid syncing into itself
    if os.path.abspath(mosaic_dir) == os.path.abspath(destination):
        print("Source and destination are identical; nothing to sync.")
        return

    os.makedirs(destination, exist_ok=True)

    src = os.path.join(mosaic_dir, "")   # trailing slash => copy contents
    dst = os.path.join(destination, "")  # trailing slash
    exclude = "fastqs_symlink/"

    print(f"\n=== Syncing '{mosaic_dir}' into '{destination}' with rsync ===")

    attempt = 1
    while attempt <= max_rsync_attempts:
        print(f"\n[Attempt {attempt}] Rsync from {src} to {dst} (excluding {exclude})")
        cmd = ["rsync", "-avh", "--exclude", exclude, src, dst]
        try:
            subprocess.run(cmd, check=True)
            print("✔ rsync completed successfully.")
        except subprocess.CalledProcessError as e:
            print(f"Error during rsync: {e}")
            sys.exit(1)

        # Try to remove the source directory
        print(f"→ Attempting to remove temporary directory {mosaic_dir}")
        try:
            shutil.rmtree(mosaic_dir)
            print(f"✔ Temporary directory {mosaic_dir} deleted.")
            break
        except Exception as e:
            if os.path.isdir(mosaic_dir):
                remaining = []
                for root, dirs, files in os.walk(mosaic_dir):
                    for name in files:
                        remaining.append(os.path.join(root, name))
                    for name in dirs:
                        remaining.append(os.path.join(root, name))
                if remaining:
                    print(f"Directory {mosaic_dir} not empty, {len(remaining)} items remain. Will retry rsync and removal.")
                    time.sleep(1)
                    attempt += 1
                    continue
            print(f"Error while deleting the old directory {mosaic_dir}: {e}")
            break
    else:
        print(f"Unable to fully delete {mosaic_dir} after {max_rsync_attempts} attempts.")
        if os.path.isdir(mosaic_dir):
            remaining = []
            for root, dirs, files in os.walk(mosaic_dir):
                for name in files:
                    remaining.append(os.path.join(root, name))
                for name in dirs:
                    remaining.append(os.path.join(root, name))
            if remaining:
                print(f"Remaining files/directories in {mosaic_dir}:")
                for item in remaining:
                    print(f"  - {item}")

    print(f"✔ {dest_name} synchronized in {destination}")
