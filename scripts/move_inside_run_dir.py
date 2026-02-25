import os
import shutil
import subprocess
import time
import sys

def _exists_strict(path: str) -> bool:
    """
    Drastic existence check:
      - normalize, require absolute
      - parent must exist and contain an entry exactly named 'basename(path)'
      - entry must be a real directory (no symlink), without following links
    """
    p = os.path.normpath(path)
    if not os.path.isabs(p):
        return False
    parent, base = os.path.split(p)
    if not parent or not os.path.isdir(parent):
        return False
    try:
        with os.scandir(parent) as it:
            for e in it:
                if e.name == base:
                    return e.is_dir(follow_symlinks=False) and not e.is_symlink()
    except Exception:
        return False
    return False

def move_inside_run_dir(dest_base, mosaic_dir, max_rsync_attempts=5, require_existing=True):
    """
    Synchronize 'mosaic_dir' into 'dest_base' using the SAME folder name as the source
    (e.g., MobiCorail_{run_id}), skipping 'fastqs_symlink'.
    Once transfer is complete, try to remove the source 'mosaic_dir'.
    If deletion fails because the directory is not empty, rerun rsync for any remaining
    files and retry removal (up to max_rsync_attempts).
    """
    # Pre-flight checks on destination base
    if require_existing:
        if not _exists_strict(dest_base):
            print(f"✘ Rsync skipped: destination base does not exist (strict): {dest_base}")
            return
        if not os.access(dest_base, os.W_OK):
            print(f"✘ Rsync skipped: destination base not writable: {dest_base}")
            return

    # Also check source exists
    if not os.path.isdir(mosaic_dir):
        print(f"✘ Rsync skipped: source directory does not exist: {mosaic_dir}")
        return

    # Destination name = basename of mosaic_dir, e.g. "MobiCorail_{run_id}"
    dest_name = os.path.basename(os.path.normpath(mosaic_dir))
    destination = os.path.join(dest_base, dest_name)

    # Safety guard: avoid syncing into itself
    if os.path.abspath(mosaic_dir) == os.path.abspath(destination):
        print("Source and destination are identical; nothing to sync.")
        return

    # Create only the child folder under an existing base (never create missing parents)
    try:
        os.mkdir(destination)
    except FileExistsError:
        pass
    except FileNotFoundError:
        print(f"✘ Rsync skipped: destination base truly missing: {dest_base}")
        return

    src = os.path.join(mosaic_dir, "")   # trailing slash => copy contents
    dst = os.path.join(destination, "")  # trailing slash

    # Exclude transient dirs that can cause "file has vanished", and the symlink folder
    excludes = ["fastqs_symlink/", ".nextflow/"]

    # Use --no-times to avoid "Operation not permitted" on some mounts
    rsync_cmd = ["rsync", "-avh", "--no-times"]
    for e in excludes:
        rsync_cmd += ["--exclude", e]
    rsync_cmd += [src, dst]

    print(f"\n=== Syncing '{mosaic_dir}' into '{destination}' with rsync ===")

    attempt = 1
    while attempt <= max_rsync_attempts:
        print(f"\n[Attempt {attempt}] Rsync from {src} to {dst} (excluding {', '.join(excludes)})")
        try:
            subprocess.run(rsync_cmd, check=True)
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
