"""Standalone transmission converter for a completed acquisition."""
import argparse

from hsi2pyenvi import run_transmittance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurement_folder", help="Full path to the completed raw acquisition")
    parser.add_argument("--sensor", choices=("FX10", "FX17"), default="")
    parser.add_argument("--output-dir", default="", help="Defaults to SessionFolder/<sensor>ENVI")
    parser.add_argument("--split-points", type=int, nargs="*")
    parser.add_argument("--split-axis", choices=("X", "Y"), default="X")
    parser.add_argument("--split-three", action="store_true")
    args = parser.parse_args()
    try:
        messages = []
        split_points = args.split_points
        if args.split_three and split_points is not None:
            parser.error("Choose either --split-three or --split-points")
        if not args.split_three and split_points is None:
            split_points = []
        paths = run_transmittance(args.measurement_folder, args.sensor, args.output_dir,
                                split_points=split_points, split_axis=args.split_axis,
                                messages=messages)
        print("\n".join(messages + [str(p) for p in paths]))
        return 0
    except Exception as exc:
        print(f"{type(exc).__name__}: {exc}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
