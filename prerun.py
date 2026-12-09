"""Generate sensor-specific bare-light responses before an experiment.

Run from VS Code; edit the paths below. Existing responses are replaced only
after a new valid reference has been processed. No measurement cube is generated.
"""
from pathlib import Path

from hsi2pyenvi import prepare_response, sensor_profile, calibration_for_capture, mark_response_failure


SENSORS = ["FX10"]  # Change to ["FX10", "FX17"] when both are configured.

# For multiple spectral binning modes, use a list of dictionaries per sensor.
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
        configurations = REFERENCES[sensor]
        if isinstance(configurations, dict):
            configurations = [configurations]
        for settings in configurations:
            _, profile, folder = sensor_profile(sensor)
            calibration_path = None
            try:
                capture_root = Path(settings["captures_root"])
                names = settings.get("white_refs") or profile["white_refs"]
                if not names:
                    names = sorted(p.name for p in capture_root.iterdir()
                                   if p.is_dir() and p.name.lower().startswith("whiteref"))
                if names:
                    calibration_path, _ = calibration_for_capture(sensor, capture_root / names[0])
                path = prepare_response(sensor, overwrite=True, **settings)
                print(f"{sensor}: SUCCESS — {path}")
            except Exception as exc:
                print(f"{sensor}: FAILED — {type(exc).__name__}: {exc}")
                mark_response_failure(sensor, folder, f"{type(exc).__name__}: {exc}", calibration_path)
                failed.append(sensor)
    if failed:
        print("WARNING: reference preparation failed; previous NPZ files are preserved but disabled until successful preparation.")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

