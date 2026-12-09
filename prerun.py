"""Generate sensor-specific bare-light responses before an experiment.

Run from VS Code; edit the paths below. Existing responses are replaced only
after a new valid reference has been processed. No measurement cube is generated.
"""
from pathlib import Path

from hsi2pyenvi import prepare_response, sensor_profile


SENSORS = ["FX10"]  # Change to ["FX10", "FX17"] when both are configured.

REFERENCES = {
    "FX10": {
        "captures_root": Path(r"D:\MOBA\MOBA_F10X_TRANSMITTANCE_4COLS\FX10"),
        "white_refs": ["WhiteRef_GROEN14_2018253555", "WhiteRef_GROEN14_2018527854"],
        # Set to the exact matching dark folder(s), or None to match by XML.
        "dark_refs": None,
        "stripe_index": 1,
    },
    "FX17": {
        "captures_root": Path(r"D:\MOBA\FX17"),
        "white_refs": None,  # Replace with the correct FX17 white folder name(s).
        "dark_refs": None,  # Replace with the matching FX17 dark path(s).
        "stripe_index": 1,
    },
}


def main():
    failed = []
    for sensor in SENSORS:
        try:
            path = prepare_response(sensor, overwrite=True, **REFERENCES[sensor])
            print(f"{sensor}: SUCCESS — {path}")
        except Exception as exc:
            print(f"{sensor}: FAILED — {type(exc).__name__}: {exc}")
            _, _, folder = sensor_profile(sensor)
            folder.mkdir(parents=True, exist_ok=True)
            (folder / "response.failed.txt").write_text(f"{type(exc).__name__}: {exc}", encoding="utf-8")
            failed.append(sensor)
    if failed:
        print("WARNING: reference preparation failed; previous NPZ files are preserved but disabled until successful preparation.")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
