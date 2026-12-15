"""Non-interactive FX10/FX17 transmission and reflectance conversion (MATLAB S02/S03)."""
from pathlib import Path
import argparse
from contextlib import ExitStack
import math
import os
import struct
import tempfile
import warnings
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
from scipy.signal import find_peaks, savgol_filter

FIELDS = ("Width", "Height", "OffsetX", "OffsetY", "BinningHorizontal",
          "BinningVertical", "ExposureTime", "Gain")
DEFAULT_WHITE = ("WhiteRef_GROEN14_2018253555", "WhiteRef_GROEN14_2018527854")

# Fixed paths relative to this script, independent of the current directory.
REFERENCE_ROOT = Path(__file__).resolve().parent / "references"
CALIBRATION_ROOT = Path(__file__).resolve().parent / "calibrations"
SENSOR_PROFILES = {
    "FX10": {
        "calibration_file": "wlcal2b_3210322.wls",
        "white_refs": DEFAULT_WHITE, "stripe_index": 1,
        "x_range": (1, math.inf), "y_range": (1, math.inf),
        "split_points": [350, 750],
        "wavelength_range": (525, 970),
    },
    "FX17": {
        # Set the actual bare-light capture name(s) and spatial crops here.
        # If exactly one WhiteRef exists, it can be detected automatically.
        "calibration_file": "wlcal1b.wls",
        "white_refs": (), "stripe_index": 1,
        "x_range": (1, math.inf), "y_range": (1, math.inf),
        "split_points": [200, 420],
        "wavelength_range": (1000, 1150),
    },
}


def read_config(folder):
    folder = Path(folder)
    xml = folder / (folder.name + ".xml")
    if not xml.is_file():
        entries = sorted(p for p in folder.iterdir() if p.suffix.lower() == ".xml" and p.is_file())
        if len(entries) == 1:
            xml = entries[0]
        else:
            xml = folder.parent / (folder.name + ".xml")
    if not xml.is_file():
        raise FileNotFoundError(f"No unambiguous XML for {folder}")
    for cluster in ET.parse(xml).iter("Cluster"):
        if (cluster.findtext("Name") or "").strip().lower() == "cameraparameters":
            settings = {}
            for node in cluster:
                name, value = node.findtext("Name"), node.findtext("Val")
                if name is not None and value is not None:
                    settings[name.strip()] = value.strip()
            model = settings["Model_Name"].casefold()
            values = tuple(float(settings[k]) for k in FIELDS)
            if not model or not all(math.isfinite(v) for v in values) or min(values[-2:]) <= 0:
                raise ValueError(f"Invalid settings: {xml}")
            stat = xml.stat()
            # Windows st_ctime is creation time in Python 3.10.
            created = getattr(stat, "st_birthtime", stat.st_ctime)
            return dict(zip(FIELDS, values)) | {"model": model, "created": created, "xml": str(xml)}
    raise ValueError(f"No CameraParameters cluster: {xml}")


def is_ref(p):
    return p.name.lower().startswith(("darkref", "whiteref"))


def match_references(root, measurements=None, closest=True, exclude_refs=(),
                     exclude_measurements=()):
    root = Path(root)
    children = sorted(p for p in root.iterdir() if p.is_dir())
    samples = ([root / n for n in measurements] if measurements is not None else
               [p for p in children if not is_ref(p) and p.name.lower() != "envi"])
    def excluded(p, patterns):
        return any(s.strip().casefold() in p.name.casefold() for s in patterns if s.strip())
    refs = [(p, None) for p in children if is_ref(p) and p not in samples]
    for p in samples:
        refs.extend((q, p) for q in sorted(p.iterdir()) if q.is_dir() and is_ref(q) and q not in samples)
    def safe_config(p):
        try:
            return read_config(p)
        except (OSError, ValueError, KeyError, ET.ParseError) as exc:
            warnings.warn(f"{p}: {exc}")
            return None
    configs = [(p, owner, safe_config(p)) for p, owner in refs
               if not excluded(p, exclude_refs) and
               (owner is None or not excluded(owner, exclude_measurements))]
    rows = []
    for p in samples:
        if excluded(p, exclude_measurements):
            continue
        config = safe_config(p)
        candidates = [] if config is None else [
            (q, c) for q, owner, c in configs if c is not None and
            (owner is None or owner == p) and
            all(config[k] == c[k] for k in ("model", *FIELDS))]
        def choose(prefix):
            matches = sorted((q, c) for q, c in candidates if q.name.lower().startswith(prefix))
            if closest and matches:
                matches = [min(matches, key=lambda item: abs(item[1]["created"] - config["created"]))]
            return [q for q, _ in matches]
        rows.append({"measurement": p, "dark": choose("darkref"),
                     "white": choose("whiteref"), "config": config})
    return rows


def file_list(folder):
    folder = Path(folder)
    for ext in (".png", ".tiff", ".tif"):
        files = [p for p in folder.iterdir() if p.is_file() and p.suffix.lower() == ext]
        if files:
            def key(p):
                digits = "".join(c for c in p.name if c.isascii() and c.isdigit())
                return (int(digits) if digits else math.inf, p.name)
            return sorted(files, key=key)
    raise FileNotFoundError(f"No PNG/TIFF frames in {folder}")


def resolve_range(bounds, n):
    a, b = bounds
    if b == math.inf:
        b = n
    elif b < 0:
        b = n + b
    a, b = int(math.floor(a + .5)), int(math.floor(b + .5))
    if not 1 <= a <= n or b < a:
        raise ValueError(f"Invalid range {bounds} for axis length {n}")
    if b > n:
        warnings.warn(f"Range {bounds} clipped to {n}")
    return slice(a - 1, min(b, n))


def png_shift(path):
    # MATLAB uses imfinfo.SignificantBits; PNG sBIT gives original bit depth.
    with open(path, "rb") as stream:
        stream.read(8)
        while True:
            header = stream.read(8)
            if len(header) != 8:
                break
            n, tag = struct.unpack(">I4s", header)
            if tag == b"sBIT":
                return int(stream.read(n)[0]) - 16
            if tag in (b"IDAT", b"IEND"):
                break
            stream.seek(n + 4, 1)
    return 0


def read_frame(path, offset=False):
    with Image.open(path) as image:
        raw = np.asarray(image)
    if raw.ndim != 2:
        raise ValueError(f"Expected grayscale frame: {path}")
    data = raw.astype(np.float64).T  # MATLAB transposes [L,X] to [X,L]
    if path.suffix.lower() == ".png":
        shift = png_shift(path)
        if shift < 0:
            data = np.floor(data / 2 ** (-shift))
        elif shift > 0:
            data *= 2 ** shift
    elif offset:
        data = np.maximum(data - 32768, 0)
    return data


def offset_mode(files):
    return files[0].suffix.lower() != ".png" and np.min(read_frame(files[0])) > 32768


class ReferenceUnavailable(ValueError):
    """A required reference is missing or has no usable frames."""


def dark_image(folder):
    files = file_list(folder)[1:]  # MATLAB discards first reference frame
    if not files:
        raise ReferenceUnavailable(f"Need at least two dark frames: {folder}")
    offset = offset_mode(files)
    # MATLAB isoutlier: median +/- 3 scaled MAD of per-frame mean.
    means = np.array([read_frame(p, offset).mean() for p in files])
    median = np.median(means)
    mad = 1.482602218505602 * np.median(np.abs(means - median))
    keep = np.abs(means - median) <= 3 * mad
    if not np.any(keep):
        raise ReferenceUnavailable(f"No dark frames retained: {folder}")
    if not np.all(keep):
        warnings.warn(f"Removed {np.sum(~keep)} dark outliers from {folder}")
    acc = None
    for p, ok in zip(files, keep):
        if ok:
            frame = read_frame(p, offset)
            if acc is not None and frame.shape != acc.shape:
                raise ReferenceUnavailable(f"Inconsistent dark frame shape: {p}")
            acc = frame if acc is None else acc + frame
    return acc / keep.sum()


def read_calibration(path):
    """Read the native Specim WLS file, as read_FXcalibFile.m does."""
    path = Path(path)
    values = np.loadtxt(path, ndmin=2)
    if values.shape[1] != 2 or not len(values) or not np.isfinite(values).all():
        raise ValueError(f"Expected two finite columns (wavelength, FWHM): {path}")
    if np.any(values[:, 1] <= 0):
        raise ValueError(f"Invalid FWHM in calibration: {path}")
    return values[:, 0], values[:, 1]


def sensor_calibration(sensor, calibration_root=None):
    root = CALIBRATION_ROOT if calibration_root is None else Path(calibration_root)
    return root / sensor / SENSOR_PROFILES[sensor]["calibration_file"]


def calibration_for_capture(sensor, folder, calibration_root=None):
    """Choose the camera-specific WLS whose row count matches the raw image height."""
    folder = Path(folder)
    with Image.open(file_list(folder)[0]) as image:
        bands = image.height
    base = sensor_calibration(sensor, calibration_root)
    # Same calibration family as the MATLAB reader (not the alternate _fx files).
    candidates = [base.parent / (f"wlcal{b}b_3210322.wls" if sensor == "FX10"
                                 else f"wlcal{b}b.wls") for b in (1, 2, 4, 8)]
    matches = []
    for path in candidates:
        if path.is_file():
            calibration = read_calibration(path)
            if len(calibration[0]) == bands:
                matches.append((path, calibration))
    if len(matches) != 1:
        raise ValueError(f"{sensor}: expected exactly one WLS for {bands} spectral rows "
                         f"in {folder}; found {len(matches)}. Check spectral binning/ROI and calibration files.")
    path, calibration = matches[0]
    binning = int(path.name.split("wlcal", 1)[1].split("b", 1)[0])
    config = read_config(folder)
    if config["Height"] != bands or config["BinningVertical"] != binning:
        raise ValueError(f"{sensor}: frame height {bands} selects {path.name}, but XML "
                         f"Height={config['Height']:g}, BinningVertical={config['BinningVertical']:g}. "
                         "Check spectral binning/ROI; no calibration is guessed.")
    return path, calibration


def response_location(sensor, reference_folder, calibration_path):
    """Retain the existing response.npz name for the original calibration grid."""
    name = Path(calibration_path).name
    if name == SENSOR_PROFILES[sensor]["calibration_file"]:
        return Path(reference_folder) / "response.npz"
    binning = name.split("wlcal", 1)[1].split("b", 1)[0]
    return Path(reference_folder) / f"response_{binning}b.npz"


def response_failure_path(response_path):
    return Path(response_path).with_suffix(".failed.txt")


def mark_response_failure(sensor, reference_folder, reason, calibration_path=None):
    """Disable the failed grid, or all grids when the missing capture prevents identifying it."""
    folder = Path(reference_folder)
    folder.mkdir(parents=True, exist_ok=True)
    if calibration_path is None:
        paths = [folder / "response.npz"] + [folder / f"response_{b}b.npz" for b in (1,2,4,8)]
    else:
        paths = [response_location(sensor, folder, calibration_path)]
    for path in paths:
        response_failure_path(path).write_text(str(reason), encoding="utf-8")


def scale(sample, reference):
    return (sample["ExposureTime"] / reference["ExposureTime"] *
            sample["Gain"] / reference["Gain"])


def bare_response(root, white_refs, wl, index=1, min_peak=200, half_width=1, require_dark=False, dark_refs=None):
    rows = match_references(root, white_refs, closest=False, exclude_refs=("WhiteRef",))
    if dark_refs is not None:
        overrides = [Path(p) if Path(p).is_absolute() else Path(root) / p for p in dark_refs]
        if len(overrides) == 1:
            overrides *= len(rows)
        if len(overrides) != len(rows):
            raise ValueError("Supply one dark reference or one per white capture")
        for row, dark_path in zip(rows, overrides):
            if not dark_path.is_dir():
                raise FileNotFoundError(f"Bare-light dark reference not found: {dark_path}")
            dc = read_config(dark_path)
            if row["config"] is None or any(row["config"][k] != dc[k] for k in ("model", *FIELDS)):
                raise ReferenceUnavailable(f"Bare-light dark settings do not match {row['measurement']}: {dark_path}")
            row["dark"] = [dark_path]
    next_index = 1
    for row in rows:
        folder, config = row["measurement"], row["config"]
        if config is None:
            raise ReferenceUnavailable(f"Missing or invalid white reference XML: {folder}")
        dark = 0
        if row["dark"]:
            d = row["dark"][0]
            dark = dark_image(d) * scale(config, read_config(d))
        else:
            if require_dark:
                raise ReferenceUnavailable(f"No compatible dark for bare light {folder}")
            warnings.warn(f"No compatible dark for bare light {folder}; using uncorrected counts")
        files = file_list(folder)
        offset = offset_mode(files)
        acc = None
        for file in files:
            frame = read_frame(file, offset)
            if np.ndim(dark) and frame.shape != dark.shape:
                raise ReferenceUnavailable(f"Bare-light/dark frame shape mismatch: {file}")
            if acc is not None and frame.shape != acc.shape:
                raise ReferenceUnavailable(f"Inconsistent bare-light frame shape: {file}")
            frame = frame - dark
            acc = frame if acc is None else acc + frame
        image_mean = acc / len(files)
        if image_mean.shape[1] != len(wl):
            raise ValueError(f"Calibration band count mismatch: {folder}")
        band_max = np.nanmax(image_mean, axis=0)
        valid = np.flatnonzero(np.isfinite(band_max))
        if not len(valid):
            raise ValueError(f"No finite bands: {folder}")
        bright = valid[np.argsort(-band_max[valid], kind="stable")[:5]]
        profile = np.nanmean(image_mean[:, bright], axis=1)
        profile -= np.median(profile[np.isfinite(profile)])
        detection = np.where(np.isfinite(profile), profile, -np.inf)
        peaks, _ = find_peaks(np.r_[-np.inf, detection, -np.inf],
                              height=min_peak, distance=2 * half_width + 1)
        columns = peaks - 1
        spectra = [np.nanmean(image_mean[max(0, c-half_width):c+half_width+1], axis=0)
                   for c in columns]
        for j, spectrum in enumerate(spectra):
            print(f"Bare stripe {next_index+j}: {folder.name}, column {columns[j]+1}")
            if next_index + j == index:
                return validate_response(spectrum), config, folder, int(columns[j]+1)
        next_index += len(spectra)
        if len(spectra) > 1:
            # MATLAB mean index is peak-normalized; not appropriate for raw-DN normalization.
            if index == next_index:
                raise ValueError("Select an individual stripe, not the peak-normalized mean index")
            next_index += 1
    raise ReferenceUnavailable(f"Bare-light stripe index {index} not found")


def validate_response(spectrum):
    spectrum = np.asarray(spectrum, dtype=float)
    if not np.any(np.isfinite(spectrum) & (spectrum > 0)):
        raise ReferenceUnavailable("Bare-light spectrum has no positive finite peak")
    return np.where(np.isfinite(spectrum) & (spectrum > 0) & (spectrum < 4090), spectrum, np.nan)


def smooth_spectral(a, frame_len=11, degree=2):
    """Local polynomial SG. For missing values, fit only finite samples."""
    if frame_len % 2 != 1 or not degree < frame_len <= a.shape[-1]:
        raise ValueError("Invalid Savitzky-Golay frame length or degree")
    if np.all(np.isfinite(a)):
        return savgol_filter(a, frame_len, degree, axis=-1, mode="interp")
    flat = a.reshape(-1, a.shape[-1])
    # Fast path for fully finite spectra; local polynomial for remaining ones.
    out = np.empty_like(flat)
    good = np.all(np.isfinite(flat), axis=1)
    if good.any():
        out[good] = savgol_filter(flat[good], frame_len, degree, axis=-1, mode="interp")
    bad = flat[~good]
    if len(bad):
        result = np.full_like(bad, np.nan)
        n = a.shape[-1]
        half = frame_len // 2
        for i in range(n):
            start = min(max(0, i-half), n-frame_len)
            end = start + frame_len
            x = np.arange(start, end) - i
            window = bad[:, start:end]
            finite = np.isfinite(window)
            masks, inverse = np.unique(finite, axis=0, return_inverse=True)
            inverse = inverse.ravel()
            for j, mask in enumerate(masks):
                if mask.sum() > degree:
                    design = np.vander(x[mask], degree+1, increasing=True)
                    weights = np.linalg.pinv(design)[0]
                    result[inverse == j, i] = window[inverse == j][:, mask] @ weights
        out[~good] = result
    return out.reshape(a.shape)


def quantize(a, factor):
    valid = np.isfinite(a)
    scaled = a[valid] * factor
    rounded = np.copysign(np.floor(np.abs(scaled) + .5), scaled)
    clipped = int(np.count_nonzero((rounded < -32767) | (rounded > 32767)))
    out = np.full(a.shape, -32768, dtype="<i2")
    out[valid] = np.clip(rounded, -32767, 32767).astype("<i2")
    return out, clipped


def header_text(samples, lines, wl, fwhm, datatype, factor, metadata):
    def vector(values):
        return "{" + ", ".join(format(float(v), ".12g") for v in values) + "}"
    description = " | ".join(f"{k}: {v}" for k, v in metadata.items())
    description = description.replace("{", "(").replace("}", ")").replace("\n", " ")
    return "\n".join([
        "ENVI", "description = {" + description + "}", f"samples = {samples}",
        f"lines = {lines}", f"bands = {len(wl)}", "header offset = 0",
        "file type = ENVI Standard", f"data type = {2 if datatype == 'int16' else 4}",
        "interleave = bip", "byte order = 0", "wavelength units = Nanometers",
        f"reflectance scale factor = {factor}", 
        f"data ignore value = {'-32768' if datatype == 'int16' else 'NaN'}",
        "wavelength = " + vector(wl), "fwhm = " + vector(fwhm), ""])


def split_regions(split_points, axis, nx, ny):
    """Return non-overlapping (X, Y) slices in cropped cube coordinates.

    Cut positions are MATLAB-style 1-based indices of the last pixel/line
    in each preceding piece. At most two cuts (three pieces) are allowed.
    """
    axis = str(axis).strip().upper()
    if axis not in ("X", "Y"):
        raise ValueError("split_axis must be X or Y")
    points = np.asarray([] if split_points is None else split_points)
    if points.ndim != 1 or points.size > 2:
        raise ValueError("split_points must be a 1D array of zero, one or two cut indices")
    if points.size and (points.dtype.kind not in "iuf" or
                        not np.all(np.isfinite(points)) or
                        not np.all(points == np.floor(points))):
        raise ValueError("split_points must contain finite integer indices")
    n = nx if axis == "X" else ny
    if points.size and (np.any(points <= 0) or np.any(points >= n) or
                        np.any(np.diff(points.astype(float)) <= 0)):
        raise ValueError(f"split_points must be strictly increasing between 1 and {n-1}")
    cuts = [0, *points.astype(int).tolist(), n]
    return [(slice(a, b), slice(0, ny)) if axis == "X" else
            (slice(0, nx), slice(a, b)) for a, b in zip(cuts[:-1], cuts[1:])]


def process_measurement(row, output_dir, calibration, response, ref_config, ref_path,
                        stripe_column, x_range, y_range, wavelength_range, datatype,
                        apply_savgol, frame_len, degree, overwrite=False, calibration_file="", response_file=None,
                        split_points=None, split_axis="X", reference_failure=None, messages=None,
                        preset_points=None, reflectance=False):
    folder, config = row["measurement"], row["config"]
    if config is None:
        raise ValueError(f"No valid acquisition XML for {folder}")
    wl, fwhm = calibration
    bands = np.flatnonzero((wl >= wavelength_range[0]) & (wl <= wavelength_range[1]))
    if not len(bands):
        raise ValueError("Wavelength range selects no bands")
    if not np.all(np.diff(bands) == 1):
        raise ValueError("Wavelength selection is not contiguous")
    reasons = [reference_failure] if reference_failure else []
    if not reflectance and response is None and not reasons:
        reasons.append("Missing bare-light response")
    elif response is not None and not np.any(np.isfinite(response[bands])):
        reasons.append("No usable bare-light response within the selected wavelength range")
    dark_path = row["dark"][0] if row["dark"] else None
    white_path = row["white"][0] if row["white"] else None
    white_config = white = None
    if reflectance and white_path is None:
        reasons.append("No compatible sample white reference")
    dark_config = None
    dark = None
    if dark_path is None:
        reasons.append("No compatible sample dark reference")
    elif not reasons:
        try:
            dark_config = read_config(dark_path)
            dark = dark_image(dark_path) * scale(config, dark_config)
        except (FileNotFoundError, ReferenceUnavailable) as exc:
            reasons.append(f"Sample dark unavailable: {exc}")
        except (OSError, ValueError, KeyError, ET.ParseError) as exc:
            if not reflectance:
                raise
            reasons.append(f"Sample dark unavailable: {exc}")
    if reflectance and not reasons:
        try:
            white_config = read_config(white_path)
            white = dark_image(white_path) * scale(config, white_config)
        except (OSError, ValueError, KeyError, ET.ParseError) as exc:
            reasons.append(f"Sample white unavailable: {exc}")
    files = file_list(folder)
    ys = resolve_range(y_range, len(files))
    files = files[ys]
    offset = offset_mode(files)
    shape = read_frame(files[0], offset).shape
    if shape[1] != len(wl):
        raise ValueError("Sample frame/calibration band mismatch")
    if reflectance and not reasons:
        if dark.shape != shape or white.shape != shape:
            reasons.append("Sample/reference frame shape mismatch")
        elif not np.any(np.isfinite(white - dark) & ((white - dark) != 0)):
            reasons.append("White minus dark has no usable signal")
    raw_dn = bool(reasons)
    if raw_dn:
        warning = f"WARNING: {folder.name}: {'; '.join(reasons)}. Exported raw DN (white=1, dark=0)."
        if messages is not None:
            messages.append(warning)
        warnings.warn(warning)
        # float32 represents all native uint16 DN values exactly, unlike signed int16.
        # Do not normalize, clip or smooth fallback data.
        datatype, apply_savgol = "single", False
        divisor, dark = 1, None
    else:
        if dark.shape != shape:
            raise ValueError("Sample/dark shape mismatch")
        divisor = (white - dark) if reflectance else response[bands] * scale(config, ref_config)
    requested_frame_len = frame_len
    if apply_savgol and frame_len > len(bands):
        frame_len = len(bands) if len(bands) % 2 else len(bands)-1
        if frame_len <= degree:
            apply_savgol = False
            warning = f"WARNING: {folder.name}: too few bands for Savitzky-Golay; smoothing skipped."
        else:
            warning = f"WARNING: {folder.name}: Savitzky-Golay window reduced to {frame_len} bands."
        warnings.warn(warning)
        if messages is not None:
            messages.append(warning)
    xs = resolve_range(x_range, shape[0])
    factor = (1e4 if reflectance else 1e7) if datatype == "int16" else 1
    if preset_points is not None:
        # Presets are original camera X coordinates, not cropped indices.
        split_points = [point - xs.start for point in preset_points]
    regions = split_regions(split_points, split_axis, xs.stop-xs.start, len(files))
    outputs = []
    for i, (px, py) in enumerate(regions, 1):
        name = folder.name if len(regions) == 1 else f"{folder.name}_{i}"
        out = Path(output_dir) / name
        hdr, dat = Path(str(out)+".hdr"), Path(str(out)+".dat")
        if not overwrite and (hdr.exists() or dat.exists()):
            raise FileExistsError(f"Output already exists: {out}")
        outputs.append((hdr, dat, px, py))
    metadata = {"path": str(folder), "pathD": str(dark_path) if not raw_dn else "", "pathW": "",
                "exp": config["ExposureTime"], "gain": config["Gain"],
                "expD": dark_config["ExposureTime"] if not raw_dn else "",
                "gainD": dark_config["Gain"] if not raw_dn else "",
                "expW": config["ExposureTime"], "expDW": config["ExposureTime"],
                "gainW": config["Gain"], "gainDW": config["Gain"], "pathDW": "",
                "DIC": int(not raw_dn), "WIC": 0, "autoref": 0, "saturationcorrection": 0,
                "Xres": 1, "Yres": 1, "Lres": 1, "calibrationfile": str(calibration_file),
                "Xrange": f"[{xs.start+1} {xs.stop}]", "Yrange": f"[{ys.start+1} {ys.stop}]",
                "Lrange": f"[{bands[0]+1} {bands[-1]+1}]",
                "bare_light": str(ref_path) if not raw_dn else "", "bare_light_column": stripe_column if not raw_dn else "",
                "responseScale": scale(config, ref_config) if not raw_dn and not reflectance else 1,
                "normalization_status": "raw_dn" if raw_dn else ("reflectance" if reflectance else "transmittance"),
                "data_units": "DN" if raw_dn else "fraction",
                "reflectance_scale_factor": factor,
                "data_ignore_value": -32768 if datatype == "int16" else "NaN",
                "applySavgol": apply_savgol, "FrameLen": frame_len, "Degree": degree,
                "requestedFrameLen": requested_frame_len,
                "BinningHorizontal": config["BinningHorizontal"], "BinningVertical": config["BinningVertical"],
                "native_spectral_bands": len(wl)}
    if raw_dn:
        metadata.update(reference_warning="; ".join(reasons), white=1, dark=0)
    elif reflectance:
        metadata.update(pathW=str(white_path), WIC=1,
                        expW=white_config["ExposureTime"], gainW=white_config["Gain"],
                        expDW=dark_config["ExposureTime"], gainDW=dark_config["Gain"],
                        pathDW=str(dark_path))
    else:
        metadata["bare_light_exposure"] = ref_config["ExposureTime"]
        metadata["bare_light_gain"] = ref_config["Gain"]
        if response_file is not None:
            metadata["response_file"] = str(response_file)
    clipped = 0
    with tempfile.TemporaryDirectory(dir=output_dir) as tmp:
        pairs = [(Path(tmp)/f"cube{i}.hdr", Path(tmp)/f"cube{i}.dat")
                 for i in range(len(outputs))]
        with ExitStack() as stack:
            streams = [stack.enter_context(open(dat, "wb")) for _, dat in pairs]
            for line, file in enumerate(files):
                frame = read_frame(file, offset)
                if frame.shape != shape:
                    raise ValueError(f"Inconsistent sample frame shape: {file}")
                if raw_dn:
                    a = frame[xs][:, bands]
                elif reflectance:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        a = (frame[xs][:, bands] - dark[xs][:, bands]) / divisor[xs][:, bands]
                    a[divisor[xs][:, bands] == 0] = np.nan
                    a = np.maximum(a, -2)  # S02 clips the ratio, not the numerator
                else:
                    a = np.maximum(frame[xs][:, bands] - dark[xs][:, bands], -2)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        a = a / divisor
                if apply_savgol:
                    a = smooth_spectral(a, frame_len, degree)
                if datatype == "int16":
                    a, count = quantize(a, factor)
                    clipped += count
                else:
                    a = a.astype("<f4")
                for stream, (_, _, px, py) in zip(streams, outputs):
                    if py.start <= line < py.stop:
                        a[px].tofile(stream)
        for (temp_hdr, _), (_, _, px, py) in zip(pairs, outputs):
            piece_metadata = metadata.copy()
            if len(regions) > 1:
                piece_metadata.update(
                    Xrange=f"[{xs.start+px.start+1} {xs.start+px.stop}]",
                    Yrange=f"[{ys.start+py.start+1} {ys.start+py.stop}]",
                    split_axis=str(split_axis).upper(),
                    split_parent_xrange=metadata["Xrange"],
                    split_parent_yrange=metadata["Yrange"],
                )
            temp_hdr.write_text(header_text(px.stop-px.start, py.stop-py.start,
                                            wl[bands], fwhm[bands], datatype, factor,
                                            piece_metadata), encoding="utf-8")
        for (temp_hdr, temp_dat), (hdr, dat, _, _) in zip(pairs, outputs):
            os.replace(temp_dat, dat)
            os.replace(temp_hdr, hdr)
    if clipped:
        warning = f"WARNING: {folder.name}: clipped {clipped} values at scale {factor:g}."
        warnings.warn(warning)
        if messages is not None:
            messages.append(warning)
    for hdr, _, _, _ in outputs:
        print(f"Exported {hdr}")
    return [hdr for hdr, _, _, _ in outputs]


def run(root, output_dir, calibration_file, *, white_refs=DEFAULT_WHITE, stripe_index=1,
        x_range=(1, math.inf), y_range=(1, math.inf), wavelength_range=(525, 970),
        datatype="single", apply_savgol=True, frame_len=11, degree=2,
        measurements=None, overwrite=False, split_points=None, split_axis="X"):
    calibration = read_calibration(calibration_file)
    reference_failure = None
    try:
        response, config, ref_path, column = bare_response(
            root, white_refs, calibration[0], stripe_index, require_dark=True)
    except (FileNotFoundError, ReferenceUnavailable) as exc:
        response = config = ref_path = column = None
        reference_failure = f"Bare-light reference unavailable: {exc}"
    return _run_batch(root, output_dir, calibration, response, config, ref_path, column,
                      calibration_file, x_range, y_range, wavelength_range, datatype,
                      apply_savgol, frame_len, degree, measurements, overwrite,
                      split_points=split_points, split_axis=split_axis,
                      reference_failure=reference_failure)


def _run_batch(root, output_dir, calibration, response, config, ref_path, column,
               calibration_file, x_range, y_range, wavelength_range, datatype,
               apply_savgol, frame_len, degree, measurements, overwrite, sensor=None, response_file=None,
               split_points=None, split_axis="X", reference_failure=None, messages=None,
               preset_points=None, selector=None):
    if datatype not in ("int16", "single"):
        raise ValueError("datatype must be int16 or single")
    root, output_dir = Path(root).resolve(), Path(output_dir).resolve()
    if output_dir == root:
        raise ValueError("Choose a separate output directory")
    output_dir.mkdir(parents=True, exist_ok=True)
    # Name exclusions apply only to automatic batch discovery. Explicitly
    # requested acquisitions (e.g. Test1 or repeat scans) must be processed.
    exclusions = ("test", "repeat") if measurements is None else ()
    rows = match_references(root, measurements, closest=True,
                            exclude_refs=("Testei",), exclude_measurements=exclusions)
    rows = [r for r in rows if r["measurement"].resolve() != output_dir]
    if not rows:
        raise ValueError(f"No measurements selected in {root}; requested: {measurements!r}")
    if sensor:
        for row in rows:
            model = (row["config"] or {}).get("model", "").upper()
            # Only enforce identifiable camera names; some XML uses generic model names.
            for other in SENSOR_PROFILES:
                if other != sensor and other in model:
                    raise ValueError(f"{row['measurement']} is {other}, not {sensor}")
    paths = []
    for row in rows:
        if selector is not None:
            calibration, response, config, ref_path, column, calibration_file, response_file, reference_failure = selector(row)
        paths.extend(process_measurement(row, output_dir, calibration, response, config,
                                         ref_path, column, x_range, y_range, wavelength_range,
                                         datatype, apply_savgol, frame_len, degree, overwrite,
                                         calibration_file, response_file, split_points, split_axis,
                                         reference_failure, messages, preset_points))
    return paths


def sensor_profile(sensor, reference_root=None):
    sensor = str(sensor).strip().upper()
    if sensor not in SENSOR_PROFILES:
        raise ValueError(f"Unknown sensor {sensor!r}; choose FX10 or FX17")
    root = REFERENCE_ROOT if reference_root is None else Path(reference_root)
    return sensor, SENSOR_PROFILES[sensor], root / sensor


def prepare_response(sensor, *, reference_root=None, calibration_root=None,
                     captures_root=None, white_refs=None, stripe_index=None, dark_refs=None,
                     overwrite=False):
    """One-time setup from fixed bare-light captures, not called by LabVIEW."""
    sensor, profile, folder = sensor_profile(sensor, reference_root)
    folder = folder.resolve()
    captures = (folder / "captures" if captures_root is None else Path(captures_root)).resolve()
    names = tuple(white_refs or profile["white_refs"])
    if not names:
        names = tuple(sorted(p.name for p in captures.iterdir()
                             if p.is_dir() and p.name.lower().startswith("whiteref")))
        if not names:
            raise ReferenceUnavailable(f"No bare-light capture found in {captures}")
        if len(names) != 1:
            raise ValueError("Specify the exact white capture(s) in SENSOR_PROFILES")
    calibration_path, calibration = calibration_for_capture(sensor, captures / names[0], calibration_root)
    output = response_location(sensor, folder, calibration_path)
    if output.exists() and not overwrite:
        raise FileExistsError(f"Response already exists: {output}; use --overwrite intentionally")
    for name in names[1:]:
        other_path, _ = calibration_for_capture(sensor, captures / name, calibration_root)
        if other_path != calibration_path:
            raise ValueError("All bare-light captures in one preparation must use the same spectral binning")
    index = profile["stripe_index"] if stripe_index is None else stripe_index
    if index < 1:
        raise ValueError("Stripe index must be positive")
    response, config, ref_path, column = bare_response(
        captures, names, calibration[0], index, require_dark=True, dark_refs=dark_refs)
    if not np.any(np.isfinite(response)):
        raise ReferenceUnavailable("No usable bare-light response")
    model = config["model"].upper()
    if any(other != sensor and other in model for other in SENSOR_PROFILES):
        raise ValueError(f"Bare-light capture is not from {sensor}")
    folder.mkdir(parents=True, exist_ok=True)
    # Keep the original capture path as provenance; a source outside the
    # repository is allowed and is not needed during conversion.
    capture_path = (ref_path.relative_to(folder) if ref_path.is_relative_to(folder)
                    else ref_path)
    # Store the native grid and raw dark-subtracted DN with its acquisition settings.
    # Avoid pickled objects; the native WLS remains the calibration authority.
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        target = Path(tmp) / "response.npz"
        np.savez(target, sensor=sensor, wavelength_nm=calibration[0],
                 fwhm_nm=calibration[1], response_dn=response,
                 exposure=config["ExposureTime"], gain=config["Gain"],
                 capture=str(capture_path), column=column,
                 stripe_index=index, calibration_file=calibration_path.name)
        os.replace(target, output)
    response_failure_path(output).unlink(missing_ok=True)
    print(f"Prepared {output}")
    return output


def load_response(sensor, path):
    """Validate precomputed response and its sensor identity."""
    if not path.is_file():
        raise FileNotFoundError(f"Missing fixed response {path}; prepare it once first")
    with np.load(path, allow_pickle=False) as data:
        if str(data["sensor"].item()) != sensor:
            raise ValueError(f"Response {path} does not belong to {sensor}")
        wl, fwhm, response = (np.asarray(data[n], dtype=float)
                             for n in ("wavelength_nm", "fwhm_nm", "response_dn"))
        if wl.ndim != 1 or not wl.size or fwhm.shape != wl.shape or response.shape != wl.shape:
            raise ValueError(f"Invalid response dimensions: {path}")
        if not np.all(np.isfinite(wl)) or not np.all(np.isfinite(fwhm)):
            raise ValueError(f"Invalid wavelength calibration: {path}")
        response = validate_response(response)
        if not np.any(np.isfinite(response)):
            raise ReferenceUnavailable(f"No usable response: {path}")
        config = {"ExposureTime": float(data["exposure"]), "Gain": float(data["gain"])}
        if not all(np.isfinite(v) and v > 0 for v in config.values()):
            raise ValueError(f"Invalid exposure/gain: {path}")
        return (wl, fwhm), response, config, str(data["capture"].item()), int(data["column"])


def run_sensor(sensor, root, output_dir, *, reference_root=None, calibration_root=None,
               x_range=None,
               y_range=None, wavelength_range=None, datatype="single",
               apply_savgol=True, frame_len=11, degree=2, measurements=None,
               overwrite=False, split_points=None, split_axis="X",
               reference_failure=None, messages=None):
    sensor, profile, folder = sensor_profile(sensor, reference_root)
    # The configured cuts are original 1-based X coordinates. Explicit
    # Python-only manual overrides retain their existing cropped-index semantics.
    preset_points = profile["split_points"] if split_points is None else None
    if split_points is None:
        split_axis = "X"
    def select(row):
        calibration_path, calibration = calibration_for_capture(sensor, row["measurement"], calibration_root)
        path = response_location(sensor, folder, calibration_path)
        response = config = ref_path = column = None
        failure = reference_failure
        marker = response_failure_path(path)
        if failure is None and marker.is_file():
            failure = f"Bare-light preparation failed: {marker.read_text(encoding='utf-8').strip()}"
        if failure is None:
            try:
                saved, response, config, ref_path, column = load_response(sensor, path)
            except (FileNotFoundError, ReferenceUnavailable) as exc:
                failure = f"Bare-light reference unavailable for {calibration_path.name}: {exc}"
            else:
                if not all(np.array_equal(old, native) for old, native in zip(saved, calibration)):
                    raise ValueError(f"Response wavelength/FWHM grid differs from {calibration_path}; "
                                     "prepare-response again with --overwrite")
        return (calibration, response, config, folder / ref_path if ref_path is not None else None,
                column, calibration_path, path, failure)

    return _run_batch(root, output_dir, None, None, None, None, None,
                      None, profile["x_range"] if x_range is None else x_range,
                      profile["y_range"] if y_range is None else y_range,
                      profile["wavelength_range"] if wavelength_range is None else wavelength_range,
                      datatype, apply_savgol, frame_len, degree, measurements, overwrite, sensor,
                      None, split_points, split_axis, reference_failure, messages, preset_points,
                      selector=select)


def measurement_output_dir(folder, sensor, output_dir=None):
    """Route Session/FXxx/Measurement to Session/<sensor>ENVI."""
    if output_dir:
        return Path(output_dir).resolve()
    folder = Path(folder).resolve()
    sensor, _, _ = sensor_profile(sensor)
    if folder.parent.name.upper() in SENSOR_PROFILES:
        return folder.parent.parent / f"{sensor}ENVI"
    # Retain the old default for acquisitions outside the session layout.
    return folder.parent / "ENVI"


def measurement_sensor(folder, sensor):
    if sensor is None or not str(sensor).strip():
        model = read_config(folder)["model"].upper()
        candidates = [name for name in SENSOR_PROFILES if name in model]
        if len(candidates) != 1:
            raise ValueError(f"Cannot determine sensor from Model_Name={model!r}; supply FX10 or FX17")
        sensor = candidates[0]
    return sensor


def resolve_measurement_folder(measurement_folder, sensor):
    """Select the supplied sensor's copy of a session measurement."""
    folder = Path(measurement_folder)
    if sensor is not None and str(sensor).strip():
        sensor, _, _ = sensor_profile(sensor)
        parent_camera = folder.parent.name.upper()
        if parent_camera in SENSOR_PROFILES and parent_camera != sensor:
            folder = folder.parent.parent / sensor / folder.name
    return folder.resolve()


def run_transmittance(measurement_folder, sensor=None, output_dir=None, **options):
    """Convert exactly one completed acquisition, using its parent to match darks."""
    folder = resolve_measurement_folder(measurement_folder, sensor)
    if not folder.is_dir():
        raise FileNotFoundError(f"Measurement folder not found: {folder}")
    if is_ref(folder):
        raise ValueError(f"Expected a sample measurement, not a reference: {folder}")
    sensor = measurement_sensor(folder, sensor)
    destination = measurement_output_dir(folder, sensor, output_dir)
    if destination.resolve() == folder:
        raise ValueError("Choose an output directory separate from the raw measurement")
    return run_sensor(sensor, folder.parent, destination, measurements=[folder.name], **options)


# Preserve the previous Python entry point for existing callers.
run_measurement = run_transmittance


def run_reflectance(measurement_folder, sensor="", output_dir="", *,
                    calibration_root=None, x_range=None, y_range=None,
                    split_points=None, apply_savgol=True, datatype="single",
                    overwrite=False, messages=None):
    """S02 reflectance with local white/dark references and native calibration.

    None or [] disables splitting; specify one or two X cut indices.
    Unlike transmission, all native wavelengths are retained.
    """
    folder = resolve_measurement_folder(measurement_folder, sensor)
    if not folder.is_dir():
        raise FileNotFoundError(f"Measurement folder not found: {folder}")
    if is_ref(folder):
        raise ValueError(f"Expected a sample measurement, not a reference: {folder}")
    config = read_config(folder)
    if sensor is None or not str(sensor).strip():
        candidates = [name for name in SENSOR_PROFILES if name in config["model"].upper()]
        if len(candidates) != 1:
            raise ValueError("Cannot determine sensor; supply FX10 or FX17")
        sensor = candidates[0]
    sensor, profile, _ = sensor_profile(sensor)
    if any(other in config["model"].upper() for other in SENSOR_PROFILES if other != sensor):
        raise ValueError(f"Measurement does not match sensor {sensor}")
    if datatype not in ("int16", "single"):
        raise ValueError("datatype must be int16 or single")
    destination = measurement_output_dir(folder, sensor, output_dir)
    if destination in (folder, folder.parent):
        raise ValueError("Choose an output directory separate from the raw data")
    calibration_path, calibration = calibration_for_capture(sensor, folder, calibration_root)
    row = match_references(folder.parent, [folder.name], closest=True,
                           exclude_refs=("Testei",))[0]
    destination.mkdir(parents=True, exist_ok=True)
    return process_measurement(
        row, destination, calibration, None, None, None, None,
        profile["x_range"] if x_range is None else x_range,
        profile["y_range"] if y_range is None else y_range,
        (-math.inf, math.inf), datatype, apply_savgol, 11, 2,
        overwrite=overwrite, calibration_file=calibration_path,
        split_points=split_points, split_axis="X", messages=messages,
        reflectance=True)


def run_test(measurement_folder, sensor="", output_dir=""):
    """Return (True, argument report) using the converter return format."""
    arguments = (
        ("measurement_folder", measurement_folder),
        ("sensor", sensor),
        ("output_dir", output_dir),
    )
    lines = ["Python arguments received by run_test"]
    for index, (name, value) in enumerate(arguments, start=1):
        lines.append(f"{index}. {name} ({type(value).__name__}) = {value!r}")
    try:
        folder = resolve_measurement_folder(measurement_folder, sensor)
        destination = measurement_output_dir(folder, measurement_sensor(folder, sensor), output_dir)
        lines.extend((
            f"Resolved input: {folder}",
            f"Planned DAT: {destination / (folder.name + '.dat')}",
            f"Planned HDR: {destination / (folder.name + '.hdr')}",
        ))
    except (OSError, ValueError, TypeError, KeyError) as exc:
        lines.append(f"{type(exc).__name__}: {exc}")
        return False, "\n".join(lines)
    return True, "\n".join(lines)


def labview_convert_reflectance(measurement_folder, sensor="", output_dir=""):
    """LabVIEW: measurement folder, sensor -> (Boolean, String); output optional."""
    try:
        messages = []
        paths = run_reflectance(measurement_folder, sensor, output_dir, messages=messages)
        return True, "\n".join(messages + [str(p) for p in paths])
    except Exception as exc:
        return False, f"{type(exc).__name__}: {exc}"


def labview_convert_transmittance(measurement_folder, sensor="", output_dir=""):
    """Convert the latest acquisition; return success and newline-separated HDR paths."""
    try:
        messages = []
        paths = run_transmittance(measurement_folder, sensor, output_dir,
                                split_points=[], messages=messages)
        return True, "\n".join(messages + [str(p) for p in paths])
    except Exception as exc:
        return False, f"{type(exc).__name__}: {exc}"


# Compatibility for existing LabVIEW nodes.
labview_convert_measurement = labview_convert_transmittance


def labview_run(sensor, root, output_dir):
    """Three strings -> Boolean, String; splitting follows the sensor profile."""
    try:
        messages = []
        paths = run_sensor(sensor, root, output_dir, messages=messages)
        return True, "\n".join(messages + [str(p) for p in paths])
    except Exception as exc:
        return False, f"{type(exc).__name__}: {exc}"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    prep = sub.add_parser("prepare-response", help="One-time bare-light calibration")
    prep.add_argument("sensor", type=str.upper, choices=tuple(SENSOR_PROFILES))
    prep.add_argument("--captures-root", help="Original folder containing bare-light and dark captures")
    prep.add_argument("--white-refs", nargs="+")
    prep.add_argument("--dark-refs", nargs="+", help="Explicit matching dark folder(s)")
    prep.add_argument("--stripe-index", type=int)
    prep.add_argument("--overwrite", action="store_true")
    convert = sub.add_parser("convert", help="Convert measurements using a fixed sensor response")
    convert.add_argument("sensor", type=str.upper, choices=tuple(SENSOR_PROFILES))
    convert.add_argument("root")
    convert.add_argument("output_dir")
    convert.add_argument("--x-range", nargs=2, type=int)
    convert.add_argument("--y-range", nargs=2, type=int)
    convert.add_argument("--wavelength-range", nargs=2, type=float)
    convert.add_argument("--datatype", choices=("int16","single"), default="single")
    convert.add_argument("--no-savgol", action="store_true")
    convert.add_argument("--frame-len", type=int, default=11)
    convert.add_argument("--degree", type=int, default=2)
    convert.add_argument("--measurements", nargs="+")
    convert.add_argument("--overwrite", action="store_true")
    args = vars(p.parse_args())
    if args.pop("command") == "prepare-response":
        prepare_response(**args)
    else:
        args["apply_savgol"] = not args.pop("no_savgol")
        run_sensor(**args)


if __name__ == "__main__":
    main()
