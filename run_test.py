"""Run an FX10/FX17 conversion directly from VS Code (F5 or Ctrl+F5)."""
from pathlib import Path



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

# Splitting is configured in SENSOR_PROFILES in hsi2pyenvi.py.


def run_test(measurement_folder, sensor="", output_dir=""):
    """Return one multiline string showing the values received from LabVIEW."""
    arguments = (
        ("measurement_folder", measurement_folder),
        ("sensor", sensor),
        ("output_dir", output_dir),
    )
    lines = ["Python arguments received by run_test"]
    for index, (name, value) in enumerate(arguments, start=1):
        lines.append(f"{index}. {name} ({type(value).__name__}) = {value!r}")
    return "\n".join(lines)


def main():
    # Keep the argument diagnostic importable without conversion dependencies.
    from hsi2pyenvi import sensor_profile, prepare_response, run_sensor, ReferenceUnavailable, calibration_for_capture, response_location, mark_response_failure

    sensor, _, ref_folder = sensor_profile(SENSOR)
    calibration_path, _ = calibration_for_capture(sensor, MEASUREMENT)
    response_file = response_location(sensor, ref_folder, calibration_path)

    reference_failure = None
    if not response_file.is_file() or REBUILD_RESPONSE:
        try:
            prepared = prepare_response(sensor, captures_root=REFERENCE_CAPTURES,
                             white_refs=WHITE_REFS, stripe_index=STRIPE_INDEX,
                             overwrite=REBUILD_RESPONSE)
            if prepared.resolve() != response_file.resolve():
                raise ReferenceUnavailable("Bare-light and sample spectral binning do not match")
        except (FileNotFoundError, FileExistsError, ReferenceUnavailable) as exc:
            # Do not silently reuse a stale NPZ when an intentional rebuild fails.
            reference_failure = f"Bare-light reference unavailable: {exc}"
            mark_response_failure(sensor, ref_folder, exc, calibration_path)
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
        overwrite=OVERWRITE_ENVI,
        reference_failure=reference_failure, messages=messages,
    )
    print("\n".join(messages) if messages else "Success!")
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
