"""Edit the three paths/settings below and run in VS Code."""
from hsi2pyenvi import labview_convert_reflectance

MEASUREMENT_FOLDER = r"D:\MOBA\MOBA_F10X_REFLECTANCE_4COLS\FX10\TA0"
SENSOR = "FX10"
OUTPUT_DIR = ""  # defaults to ENVI beside the measurement

if __name__ == "__main__":
    success, message = labview_convert_reflectance(MEASUREMENT_FOLDER, SENSOR, OUTPUT_DIR)
    print(success)
    print(message)
    raise SystemExit(0 if success else 1)
