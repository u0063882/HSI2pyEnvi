"""Run an FX10/FX17 conversion directly from VS Code (F5 or Ctrl+F5)."""
from pathlib import Path

from hsi2pyenvi import sensor_profile, prepare_response, run_sensor, ReferenceUnavailable


# ============================================================
# SETTINGS — edit these for each test
# ============================================================

SENSOR = "FX10"

MEASUREMENT = Path(r"D:\MOBA\MOBA_F10X_TRANSMITTANCE_4COLS\FX10\BLAUW10")
OUTPUT_DIR = Path(r"D:\MOBA\FX10_PYTHON_ENVI")

# Original parent folder with the bare-light WhiteRef and matching DarkRef.
# No need to copy the raw reference captures into the repository.
REFERENCE_CAPTURES = Path(r"D:\MOBA\MOBA_F10X_TRANSMITTANCE_4COLS\FX10")
WHITE_REFS = None  # None uses SENSOR_PROFILES; FX10 uses the S03 white names.
STRIPE_INDEX = None  # None uses the fixed sensor setting (1).

# Rebuild the sensor response on every test run by default.
# Set False to reuse an existing response without the raw captures.
REBUILD_RESPONSE = True

# None uses the sensor-specific defaults.
X_RANGE = None
Y_RANGE = None
WAVELENGTH_RANGE = None
DATATYPE = "int16"
APPLY_SAVGOL = True
FRAME_LEN = 11
DEGREE = 2
OVERWRITE_ENVI = False

# Cut after these 1-based indices in the cropped HC (0, 1 or 2 cuts).
SPLIT_THREE = False  # True uses sensor-specific original X cutoffs
SPLIT_POINTS = None  # Manual cuts (leave empty when using SPLIT_THREE)
SPLIT_AXIS = "X"    # X = columns, Y = scan lines


def main():
    sensor, _, ref_folder = sensor_profile(SENSOR)
    response_file = ref_folder / "response.npz"

    reference_failure = None
    if not response_file.is_file() or REBUILD_RESPONSE:
        try:
            prepare_response(sensor, captures_root=REFERENCE_CAPTURES,
                             white_refs=WHITE_REFS, stripe_index=STRIPE_INDEX,
                             overwrite=REBUILD_RESPONSE)
        except (FileNotFoundError, ReferenceUnavailable) as exc:
            # Do not silently reuse a stale NPZ when an intentional rebuild fails.
            reference_failure = f"Bare-light reference unavailable: {exc}"
            ref_folder.mkdir(parents=True, exist_ok=True)
            (ref_folder / "response.failed.txt").write_text(str(exc), encoding="utf-8")
    else:
        print(f"Using existing response: {response_file}")

    messages = []
    paths = run_sensor(
        sensor, MEASUREMENT.parent, OUTPUT_DIR,
        measurements=[MEASUREMENT.name],
        x_range=X_RANGE, y_range=Y_RANGE,
        wavelength_range=WAVELENGTH_RANGE,
        datatype=DATATYPE, apply_savgol=APPLY_SAVGOL,
        frame_len=FRAME_LEN, degree=DEGREE,
        overwrite=OVERWRITE_ENVI, split_points=SPLIT_POINTS, split_axis=SPLIT_AXIS,
        reference_failure=reference_failure, messages=messages, split_three=SPLIT_THREE,
    )
    print("\n".join(messages) if messages else "Success!")
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()



