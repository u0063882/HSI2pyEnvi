"""Offline batch conversion of all sample folders in an FX10/FX17 dataset.

Run from VS Code (F5 or Ctrl+F5). Edit DATASETS below.
The sensor profiles and reference NPZ files are shared with LabVIEW.
"""
from pathlib import Path

from hsi2pyenvi import is_ref, run_transmittance


# ============================================================
# SETTINGS
# ============================================================

DATASETS = [
    ("FX10", Path(r"D:\MOBA\MOBA_F10X_TRANSMITTANCE_4COLS\FX10"), None),
    # ("FX17", Path(r"D:\MOBA\MOBA_F17X_TRANSMITTANCE_4COLS\FX17"), None),
]
# Each entry: (sensor, measurement root, output directory).
# None as output directory means <measurement root>/ENVI.
OVERWRITE_ENVI = False


def convert_folder(sensor, root, output_dir=None, *, overwrite=False):
    """Convert immediate sample subfolders, continuing after individual failures."""
    root = Path(root).resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"Dataset folder not found: {root}")
    destination = (root / "ENVI" if output_dir is None else Path(output_dir)).resolve()
    if destination == root:
        raise ValueError("Choose an output folder separate from the dataset root")

    samples = []
    for folder in sorted(root.iterdir(), key=lambda p: p.name.casefold()):
        if not folder.is_dir() or is_ref(folder) or folder.resolve() == destination:
            continue
        if folder.name.casefold() == "envi":
            continue
        if any(p.is_file() and p.suffix.lower() in (".png", ".tif", ".tiff")
               for p in folder.iterdir()):
            samples.append(folder)
        else:
            print(f"Skipping {folder.name}: no direct PNG/TIFF frames")
    if not samples:
        raise ValueError(f"No sample measurement folders found in {root}")

    destination.mkdir(parents=True, exist_ok=True)
    summary = {"processed": 0, "warnings": 0, "failed": 0, "outputs": []}
    print(f"\n{sensor}: {len(samples)} measurements in {root}")
    print(f"Output: {destination}")

    for i, folder in enumerate(samples, 1):
        print(f"\n[{i}/{len(samples)}] {folder.name}")
        messages = []
        try:
            paths = run_transmittance(folder, sensor, destination, overwrite=overwrite,
                                    messages=messages)
            summary["processed"] += 1
            summary["outputs"].extend(paths)
            if messages:
                summary["warnings"] += 1
                print("\n".join(messages))
            else:
                print("SUCCESS")
        except Exception as exc:
            summary["failed"] += 1
            print(f"ERROR: {type(exc).__name__}: {exc}")
    print(f"\n{sensor} summary: {summary['processed']} processed, "
          f"{summary['warnings']} with warnings, {summary['failed']} failed; "
          f"{len(summary['outputs'])} ENVI cubes exported.")
    return summary


def main():
    failed = 0
    for sensor, root, output_dir in DATASETS:
        try:
            result = convert_folder(sensor, root, output_dir, overwrite=OVERWRITE_ENVI)
            failed += result["failed"]
        except Exception as exc:
            print(f"ERROR: {sensor}: {type(exc).__name__}: {exc}")
            failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
