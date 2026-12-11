"""Standalone Specim FX10/FX17 transmission converter (MATLAB S03).

This is a deliberately self-contained, readable example: no project imports,
NPZ preparation, automatic reference search, cropping or splitting. Set the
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
# Each acquisition folder contains original monochrome PNG/TIFF frames + XML.
# A sample dark must match the sample settings; a bare-light dark must match
# the bare-light settings. The sample and bare light may have different
# exposure/gain, but must come from the same sensor and spectral grid.
SAMPLE = Path(r"D:\Data\FX10\TA0")
DARK = Path(r"D:\Data\FX10\DarkRef_sample")
BARE_LIGHT = Path(r"D:\References\FX10\WhiteRef_bare")
BARE_DARK = Path(r"D:\References\FX10\DarkRef_bare")

# Native camera-specific WLS: one row per recorded spectral pixel,
# columns = wavelength (nm), FWHM (nm). Select the file for your binning.
CALIBRATION = Path(r"D:\calibrations\FX10\wlcal2b_3210322.wls")
OUTPUT = Path(r"D:\Data\FX10\ENVI\TA0")  # file stem, WITHOUT .hdr or .dat
WAVELENGTH_RANGE = (525, 970)  # FX17: (1000, 1150); None keeps all bands
BARE_COLUMN = 368              # center of illuminated stripe, 1-based (MATLAB)
NORMALIZE = True               # False: raw decoded DN; needs only sample + WLS
SMOOTH = True                  # SG smoothing (11 bands, polynomial degree 2)
SCALE = 1e7                    # integer storage multiplier; divide by it to read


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
        # Undo 16-bit left alignment as MATLAB does with SignificantBits.
        # With no sBIT, assume that the PNG values are already native DN.
        with path.open("rb") as f:
            f.read(8)  # PNG signature
            while len(h := f.read(8)) == 8:
                n, tag = struct.unpack(">I4s", h)
                if tag == b"sBIT":
                    a = np.floor(a / 2**(16-f.read(n)[0]))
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

        # 2. Read the settings and check all explicit reference pairings.
        sample, bare = settings(SAMPLE), settings(BARE_LIGHT)
        if settings(DARK) != sample or settings(BARE_DARK) != bare:
            raise ValueError("Each dark reference must match its acquisition camera settings")
        if any(sample[k] != bare[k] for k in ("Model_Name", "Height", "OffsetY", "BinningVertical")):
            raise ValueError("Sample/bare light must use the same camera and spectral grid")
        if (sample["Width"], sample["Height"]) != shape:
            raise ValueError("Sample image dimensions do not match XML")

        # 3. Compute the dark-corrected bare-light response in native DN.
        dark = dark_mean(DARK)
        bare_dark = dark_mean(BARE_DARK)
        white = frames(BARE_LIGHT)
        get_white = reader(white)
        bare_shape = (int(bare["Width"]), int(bare["Height"]))
        if dark.shape != shape or bare_dark.shape != bare_shape:
            raise ValueError("Reference geometry must match its acquisition")
        # The user selects the illuminated stripe center (not the MATLAB
        # plotted stripe INDEX). Average its center and adjacent columns,
        # clipped at detector edges, then average all bare-light scan lines.
        col = BARE_COLUMN-1
        if not isinstance(col, (int, np.integer)) or not 0 <= col < bare_shape[0]:
            raise ValueError("Invalid 1-based bare-light stripe column")
        stripe = slice(max(0, col-1), min(bare_shape[0], col+2))
        response = np.zeros(len(wl))
        for p in white:
            a = get_white(p)
            if a.shape != bare_shape:
                raise ValueError(f"Inconsistent bare-light frame dimensions: {p}")
            response += (a-bare_dark)[stripe].mean(axis=0)
        response /= len(white)
        # S03 accepts only strictly positive, non-saturated response bands.
        # 4090 is the threshold used in MATLAB for these native camera DN.
        # Do NOT normalize the response by its peak: it is a physical DN divisor.
        response[(response <= 0) | (response >= 4090) | ~np.isfinite(response)] = np.nan
        if not np.isfinite(response[bands]).any():
            raise ValueError("No valid bare-light response in selected wavelengths")

        # 4. Scale bare-light DN to sample exposure and linear camera gain.
        # T = max(sample - dark, -2) / (response * exposure_ratio * gain_ratio)
        exposure_ratio = sample["ExposureTime"] / bare["ExposureTime"]
        gain_ratio = sample["Gain"] / bare["Gain"]
        divisor = response[bands] * exposure_ratio * gain_ratio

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
        temp_header = Path(tmp) / "cube.hdr"
        temp_header.write_text("\n".join([
            "ENVI", f"samples = {shape[0]}", f"lines = {len(files)}", f"bands = {bands.sum()}",
            "header offset = 0", "file type = ENVI Standard", f"data type = {2 if NORMALIZE else 4}",
            "interleave = bip", "byte order = 0", "wavelength units = Nanometers",
            f"reflectance scale factor = {factor}", f"data ignore value = {ignore}",
            f"description = {{normalization_status: {status} | data_units: {'fraction' if NORMALIZE else 'DN'}"
            f" | reflectance_scale_factor: {factor} | data_ignore_value: {ignore}}}",
            "wavelength = "+vector(wl[bands]), "fwhm = "+vector(fwhm[bands]), ""
        ]), encoding="utf-8")
        # Publish files only after completing the binary and header.
        temp.replace(dat)
        temp_header.replace(hdr)
    if clipped:
        warnings.warn(f"Clipped {clipped} values to int16 range at scale {SCALE:g}")
    print(hdr)
    return hdr


if __name__ == "__main__":
    convert()
