"""Standalone Specim FX10/FX17 transmission converter (MATLAB S03).

This is a deliberately self-contained, readable example: no project imports,
NPZ generation, automatic reference search, cropping or splitting. Set the
paths below and run this file. It streams one camera image at a time instead
of allocating an entire hypercube in RAM.

Dependencies: NumPy and Pillow; SciPy is needed only when SMOOTH=True.
"""
from pathlib import Path
import re
import struct
import tempfile
import warnings
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image

# ---- User settings ---------------------------------------------------------
# The sample and its matching dark contain monochrome PNG/TIFF frames + XML.
# The supplied NPZ already contains the selected, dark-corrected bare-light
# spectrum and its original exposure/gain. No raw bare-light images needed.
SAMPLE = Path(r"D:\Data\FX10\TA0")
DARK = Path(r"D:\Data\FX10\DarkRef_sample")
RESPONSE_NPZ = Path(r"D:\References\FX10\response.npz") #INCLUDED WITH THIS FILE

# Native camera-specific WLS: one row per recorded spectral pixel,
# columns = wavelength (nm), FWHM (nm). Select the file for your binning.
CALIBRATION = Path(r"D:\calibrations\FX10\wlcal2b_3210322.wls") #INCLUDED WITH THIS FILE
OUTPUT = Path(r"D:\Data\FX10\ENVI\TA0")  # file stem, WITHOUT .hdr or .dat
WAVELENGTH_RANGE = (525, 970)  # FX17: (1000, 1150); None keeps all bands
NORMALIZE = True               # False: raw decoded DN; needs only sample + WLS
SMOOTH = True                  # SG smoothing (11 bands, polynomial degree 2)
SCALE = 1e7                    # int16: max fraction 32767/SCALE (~0.328% at 1e7)


def frames(folder):
    """Return the scan lines in numeric filename order (not alphabetical)."""
    # Match the full converter/MATLAB extension priority; do not combine
    # duplicate PNG and TIFF exports of the same acquisition.
    folder = Path(folder)
    for ext in (".png", ".tiff", ".tif"):
        files = [p for p in folder.iterdir() if p.is_file() and p.suffix.lower() == ext]
        if files:
            return sorted(files, key=lambda p: (
                int("".join(re.findall(r"[0-9]", p.name)) or 0)
                if re.search(r"[0-9]", p.name) else float("inf"), p.name))
    raise ValueError(f"No image frames in {folder}")


def read(path, offset=False):
    """Decode one line-scan frame as float64 [X, wavelength]."""
    with Image.open(path) as im:
        raw = np.asarray(im)
    if raw.ndim != 2:
        raise ValueError(f"Expected grayscale image: {path}")
    # Raw camera image is [wavelength, X]; transpose to match MATLAB.
    a = raw.astype(np.float64).T
    if path.suffix.lower() == ".png":
        # The PNG sBIT chunk stores the original significant bit depth.
        # Undo left alignment in the PNG storage depth (16 bits for camera data).
        # With no sBIT, assume that the PNG values are already native DN.
        with path.open("rb") as f:
            f.read(8)  # PNG signature
            bit_depth = 16
            while len(h := f.read(8)) == 8:
                n, tag = struct.unpack(">I4s", h)
                if tag == b"IHDR":
                    header = f.read(n)
                    bit_depth = header[8]  # PNG storage depth (8 or 16 for FX data)
                    f.read(4)              # CRC
                    continue
                if tag == b"sBIT":
                    significant = f.read(n)[0]
                    if not 1 <= significant <= bit_depth:
                        raise ValueError(f"Invalid PNG significant-bit depth: {path}")
                    a = np.floor(a / 2**(bit_depth-significant))
                    break
                if tag in (b"IDAT", b"IEND"):
                    break
                f.seek(n+4, 1)  # skip chunk data and CRC
    elif offset:
        # Some camera TIFFs store unsigned DN with a 32768 offset.
        a = np.maximum(a-32768, 0)
    return a


def reader(files):
    """Detect the TIFF offset convention once per acquisition."""
    offset = files[0].suffix.lower() != ".png" and read(files[0]).min() > 32768
    return lambda p: read(p, offset)


def dark_mean(folder):
    """Calculate a two-dimensional average dark image [X, wavelength]."""
    # The first recorded reference frame is discarded (camera startup issue).
    files = frames(folder)[1:]
    if not files:
        raise ValueError(f"Need at least two dark frames: {folder}")
    get = reader(files)
    shape = get(files[0]).shape
    # Identify anomalous reference frames by their overall mean DN.
    # 1.4826 converts MAD to a robust estimate of standard deviation;
    # retain only frames within three robust standard deviations.
    means = []
    for p in files:
        a = get(p)
        if a.shape != shape:
            raise ValueError(f"Inconsistent dark frame dimensions: {p}")
        means.append(a.mean())
    means = np.array(means)
    median = np.median(means)
    keep = abs(means-median) <= 3*1.482602218505602*np.median(abs(means-median))
    if not keep.all():
        warnings.warn(f"Discarded {np.count_nonzero(~keep)} dark outliers: {folder}")
    # Average corresponding detector pixels, not all pixels in the image.
    return sum(get(p) for p, k in zip(files, keep) if k) / keep.sum()


def settings(folder):
    """Read acquisition settings from the original LabVIEW XML."""
    folder = Path(folder)
    xml = folder / (folder.name + ".xml")
    if not xml.is_file():
        candidates = [p for p in folder.iterdir() if p.suffix.lower() == ".xml" and p.is_file()]
        xml = candidates[0] if len(candidates) == 1 else folder.parent / (folder.name + ".xml")
    for cluster in ET.parse(xml).iter("Cluster"):
        if (cluster.findtext("Name") or "").strip().lower() == "cameraparameters":
            fields = {node.findtext("Name"): node.findtext("Val") for node in cluster}
            keys = ("Width", "Height", "OffsetX", "OffsetY", "BinningHorizontal",
                    "BinningVertical", "ExposureTime", "Gain")
            config = {k: float(fields[k]) for k in keys}
            config["Model_Name"] = fields["Model_Name"].strip().casefold()
            if (not config["Model_Name"] or not all(np.isfinite(config[k]) for k in keys)
                    or any(config[k] <= 0 for k in keys if not k.startswith("Offset"))):
                raise ValueError(f"Invalid camera settings: {xml}")
            return config
    raise ValueError(f"No CameraParameters in {xml}")


def smooth_spectra(a, window):
    """SG filter along wavelength, omitting invalid bands in local fits."""
    from scipy.signal import savgol_filter
    # Standard SG is sufficient for complete spectra. NaNs require local
    # least-squares fits using only valid wavelengths in the same window.
    if np.isfinite(a).all():
        return savgol_filter(a, window, 2, axis=-1, mode="interp")
    out = np.full_like(a, np.nan)
    good = np.isfinite(a).all(axis=1)
    if good.any():
        out[good] = savgol_filter(a[good], window, 2, axis=-1, mode="interp")
    bad = a[~good]
    result = np.full_like(bad, np.nan)
    # Shift the full window inward at spectral endpoints, as in S03.
    for i in range(a.shape[1]):
        start = min(max(0, i-window//2), a.shape[1]-window)
        x = np.arange(start, start+window) - i
        values = bad[:, start:start+window]
        masks, inverse = np.unique(np.isfinite(values), axis=0, return_inverse=True)
        inverse = inverse.ravel()
        for j, mask in enumerate(masks):
            if mask.sum() >= 3:  # at least three points for degree 2
                design = np.vander(x[mask], 3, increasing=True)
                # Polynomial evaluated at x=0 is its constant term.
                result[inverse == j, i] = values[inverse == j][:, mask] @ np.linalg.pinv(design)[0]
    out[~good] = result
    return out


def convert():
    # 1. Read wavelength calibration and select the desired spectral range.
    cal = np.loadtxt(CALIBRATION, ndmin=2)
    if cal.shape[1] != 2 or not len(cal) or not np.isfinite(cal).all() or np.any(cal[:, 1] <= 0):
        raise ValueError("Expected native WLS with finite wavelength and positive FWHM columns")
    wl, fwhm = cal.T
    if np.any(wl <= 0) or not np.all(np.diff(wl) > 0):
        raise ValueError("Native FX wavelength calibration must be strictly increasing and positive")
    if WAVELENGTH_RANGE is not None:
        lo, hi = WAVELENGTH_RANGE
        if not (np.isfinite(lo) and np.isfinite(hi) and lo <= hi):
            raise ValueError("WAVELENGTH_RANGE must be an increasing finite interval or None")
    bands = np.ones(len(wl), bool) if WAVELENGTH_RANGE is None else (
        (wl >= WAVELENGTH_RANGE[0]) & (wl <= WAVELENGTH_RANGE[1]))
    files = frames(SAMPLE)
    get = reader(files)
    shape = get(files[0]).shape  # [number of X pixels, number of bands]
    if shape[1] != len(wl) or not bands.any():
        raise ValueError("Wavelength calibration/range does not match image height")
    if NORMALIZE:
        if not np.isfinite(SCALE) or SCALE <= 0:
            raise ValueError("SCALE must be finite and positive")

        # 2. Read the sample XML and validate the sample dark reference.
        sample = settings(SAMPLE)
        if settings(DARK) != sample:
            raise ValueError("Sample dark reference must match sample camera settings")
        if (sample["Width"], sample["Height"]) != shape:
            raise ValueError("Sample image dimensions do not match XML")
        dark = dark_mean(DARK)
        if dark.shape != shape:
            raise ValueError("Sample/dark frame dimensions do not match")

        # 3. Load the supplied, precomputed bare-light response.
        # The NPZ contains raw dark-subtracted DN, not a peak-normalized
        # spectrum. It also stores the native wavelength/FWHM grid and
        # the exposure and linear gain at which the bare light was recorded.
        # Do NOT subtract another dark from this response or detect peaks.
        # The production prerun leaves a failure marker beside a stale NPZ.
        # Do not accidentally use such a reference if the marker was supplied.
        marker = Path(RESPONSE_NPZ).with_suffix(".failed.txt")
        if marker.is_file():
            raise ValueError(f"Response marked unavailable: {marker}")
        with np.load(RESPONSE_NPZ, allow_pickle=False) as ref:
            sensor = str(ref["sensor"].item()).upper()
            ref_wl = np.asarray(ref["wavelength_nm"], dtype=float)
            ref_fwhm = np.asarray(ref["fwhm_nm"], dtype=float)
            response = np.asarray(ref["response_dn"], dtype=float)
            bare_exp = float(ref["exposure"].item())
            bare_gain = float(ref["gain"].item())
            # The standard response NPZ stores the WLS filename as provenance.
            # If it identifies the binning, verify that against the sample XML.
            cal_name = str(ref["calibration_file"].item()) if "calibration_file" in ref else ""
        if sensor not in ("FX10", "FX17"):
            raise ValueError(f"Unknown response sensor: {sensor}")
        models = [name for name in ("FX10", "FX17") if name in sample["Model_Name"].upper()]
        if models != [sensor]:
            raise ValueError(f"Response sensor {sensor} does not match sample XML model")
        if (not np.array_equal(ref_wl, wl) or not np.array_equal(ref_fwhm, fwhm)
                or response.shape != wl.shape):
            raise ValueError("NPZ response and native WLS spectral grids do not match")
        for name in (cal_name, Path(CALIBRATION).name):
            binning = re.match(r"wlcal(\d+)b", name, re.IGNORECASE)
            if binning and sample["BinningVertical"] != int(binning.group(1)):
                raise ValueError("NPZ/WLS calibration binning does not match sample XML")
        if not all(np.isfinite(v) and v > 0 for v in (bare_exp, bare_gain)):
            raise ValueError("Invalid exposure/gain in response NPZ")
        # Retain only strictly positive, non-saturated response values,
        # as in MATLAB S03. Existing invalid bands remain NaN.
        response[(response <= 0) | (response >= 4090) | ~np.isfinite(response)] = np.nan
        if not np.isfinite(response[bands]).any():
            raise ValueError("No valid bare-light response in selected wavelengths")

        # 4. Scale the saved bare-light DN to sample exposure and linear gain.
        # T = max(sample - dark, -2) / (response * exposure_ratio * gain_ratio)
        exposure_ratio = sample["ExposureTime"] / bare_exp
        gain_ratio = sample["Gain"] / bare_gain
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            divisor = response[bands] * exposure_ratio * gain_ratio
        if np.any(~np.isfinite(divisor[np.isfinite(response[bands])])) or np.any(divisor == 0):
            raise ValueError("Invalid scaled reference divisor; check XML and NPZ exposure/gain")
        # Report how many selected bands start out invalid. SG may reconstruct
        # them where the local polynomial has enough valid observations.
        invalid_bands = np.count_nonzero(~np.isfinite(divisor))
        if invalid_bands:
            warnings.warn(f"{invalid_bands} selected response bands are invalid before smoothing")

    # 5. Export one line at a time to avoid a large in-memory cube.
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    hdr, dat = Path(str(OUTPUT)+".hdr"), Path(str(OUTPUT)+".dat")
    if hdr.exists() or dat.exists():
        raise FileExistsError(f"Output already exists: {OUTPUT}")
    clipped = 0
    with tempfile.TemporaryDirectory(dir=OUTPUT.parent) as tmp:
        temp = Path(tmp) / "cube.dat"
        with temp.open("wb") as f:
            for p in files:
                a = get(p)
                if a.shape != shape:
                    raise ValueError(f"Inconsistent frame dimensions: {p}")
                a = a[:, bands]
                if NORMALIZE:
                    # Clamp the dark-subtracted SAMPLE (not the final ratio).
                    # The output is a fraction of direct light, not percent.
                    a = np.maximum(a-dark[:, bands], -2)/divisor
                    if SMOOTH:
                        # Short spectral ranges need a smaller odd window.
                        window = min(11, a.shape[-1] if a.shape[-1]%2 else a.shape[-1]-1)
                        if window > 2:
                            a = smooth_spectra(a, window)
                    # Signed int16 stores scaled fractions compactly.
                    # Reserve -32768 for missing values and round as MATLAB.
                    valid = np.isfinite(a)
                    out = np.full(a.shape, -32768, dtype="<i2")
                    z = a[valid]*SCALE
                    z = np.sign(z)*np.floor(abs(z)+.5)
                    clipped += np.count_nonzero((z < -32767) | (z > 32767))
                    out[valid] = np.clip(z, -32767, 32767)
                else:
                    # Raw DN retains the decoded counts (no smoothing or clipping).
                    # float32 exactly represents all unsigned 16-bit DN values.
                    out = a.astype("<f4")
                # BIP: each pixel's full spectrum is contiguous; next X,
                # then next scan line Y. Explicit little-endian byte order.
                out.tofile(f)

        # 6. ENVI header describes how to reconstruct the [Y, X, wavelength] cube.
        # Read normalized values as stored int16 / SCALE (ignore -32768).
        vector = lambda a: "{" + ", ".join(map(str, a)) + "}"
        factor = SCALE if NORMALIZE else 1
        ignore = "-32768" if NORMALIZE else "NaN"
        status = "transmittance" if NORMALIZE else "raw_dn"
        # Record enough provenance to reproduce which reference was used.
        metadata = f" | calibrationfile: {CALIBRATION.name}"
        if NORMALIZE:
            metadata += (f" | sensor: {sensor} | response_file: {Path(RESPONSE_NPZ).name}"
                         f" | exp: {sample['ExposureTime']} | gain: {sample['Gain']}"
                         f" | bare_light_exposure: {bare_exp} | bare_light_gain: {bare_gain}"
                         f" | applySavgol: {SMOOTH} | clipped_values: {clipped}")
        # Braces delimit the ENVI description; escape them in filenames.
        metadata = metadata.replace("{", "(").replace("}", ")").replace("\n", " ")
        temp_header = Path(tmp) / "cube.hdr"
        temp_header.write_text("\n".join([
            "ENVI", f"samples = {shape[0]}", f"lines = {len(files)}", f"bands = {bands.sum()}",
            "header offset = 0", "file type = ENVI Standard", f"data type = {2 if NORMALIZE else 4}",
            "interleave = bip", "byte order = 0", "wavelength units = Nanometers",
            f"reflectance scale factor = {factor}", f"data ignore value = {ignore}",
            f"description = {{normalization_status: {status} | data_units: {'fraction' if NORMALIZE else 'DN'}"
            f" | reflectance_scale_factor: {factor} | data_ignore_value: {ignore}{metadata}}}",
            "wavelength = "+vector(wl[bands]), "fwhm = "+vector(fwhm[bands]), ""
        ]), encoding="utf-8")
        # Publish files only after completing the binary and header.
        temp.replace(dat)
        try:
            temp_header.replace(hdr)
        except OSError:
            dat.unlink(missing_ok=True)
            raise
    if clipped:
        warnings.warn(f"Clipped {clipped} values to int16 range at scale {SCALE:g}")
    print(hdr)
    return hdr


if __name__ == "__main__":
    convert()
