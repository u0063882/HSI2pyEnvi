"""Standalone command-line entry point for a completed LabVIEW acquisition."""
import argparse

from hsi2pyenvi import labview_convert_measurement


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurement_folder", help="Full path to the completed raw acquisition")
    parser.add_argument("--sensor", choices=("FX10", "FX17"), default="")
    parser.add_argument("--output-dir", default="")
    parser.add_argument("--split-points", type=int, nargs="*")
    parser.add_argument("--split-axis", choices=("X", "Y"), default="X")
    parser.add_argument("--split-three", action="store_true")
    args = parser.parse_args()
    success, message = labview_convert_measurement(**vars(args))
    print(message)
    return 0 if success else 1


if __name__ == "__main__":
    raise SystemExit(main())

