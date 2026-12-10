"""Standalone PNG/TIFF -> ENVI converter for Specim FX10/FX17.
Edit the paths and acquisition settings below. No other project files needed
except the original camera WLS and recorded sample/reference folders.
Dependencies: numpy, Pillow (scipy only for optional smoothing).
"""
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image

SAMPLE = Path(r"D:\Data\FX10\TA0")
DARK = Path(r"D:\Data\FX10\DarkRef_sample")
BARE_LIGHT = Path(r"D:\References\FX10\WhiteRef_bare")
BARE_DARK = Path(r"D:\References\FX10\DarkRef_bare")
CALIBRATION = Path(r"D:\calibrations\FX10\wlcal2b_3210322.wls")
OUTPUT = Path(r"D:\Data\FX10\ENVI\TA0")
WAVELENGTH_RANGE = (525, 970)  # FX17: (1000, 1150); None keeps all bands
BARE_COLUMN = 368             # chosen illuminated stripe, 1-based
NORMALIZE = True               # False: export raw DN without references
SMOOTH = True                  # optional 11-band, degree-2 Savitzky–Golay
SCALE = 1e7                    # normalized int16; raw DN is float32


def frames(folder):
    files = sorted((p for p in Path(folder).iterdir()
                    if p.is_file() and p.suffix.lower() in (".png", ".tif", ".tiff")),
                   key=lambda p: (int("".join(re.findall(r"\d", p.name)) or 0), p.name))
    if not files:
        raise ValueError(f"No image frames in {folder}")
    return files


def read(path, offset=False):
    with Image.open(path) as im:
        a = np.asarray(im, dtype=np.float64).T  # [wavelength, X] -> [X, wavelength]
    if a.ndim != 2:
        raise ValueError(f"Expected grayscale image: {path}")
    if path.suffix.lower() == ".png":
        # Honor the original significant-bit depth, if present.
        with path.open("rb") as f:
            f.read(8)
            while len(h := f.read(8)) == 8:
                n, tag = struct.unpack(">I4s", h)
                if tag == b"sBIT":
                    a = np.floor(a / 2**(16-f.read(n)[0]))
                    break
                if tag in (b"IDAT", b"IEND"):
                    break
                f.seek(n+4, 1)
    elif offset:
        a = np.maximum(a-32768, 0)
    return a


def reader(files):
    offset = files[0].suffix.lower() != ".png" and read(files[0]).min() > 32768
    return lambda p: read(p, offset)


def dark_mean(folder):
    files = frames(folder)[1:]  # discard first frame, as in MATLAB
    if not files:
        raise ValueError(f"Need at least two dark frames: {folder}")
    get = reader(files)
    means = np.array([get(p).mean() for p in files])
    median = np.median(means)
    keep = abs(means-median) <= 3*1.482602218505602*np.median(abs(means-median))
    return sum(get(p) for p,k in zip(files,keep) if k) / keep.sum()


def exposure_gain(folder):
    xml = folder / (folder.name + ".xml")
    if not xml.is_file():
        candidates = list(folder.glob("*.xml"))
        xml = candidates[0] if len(candidates) == 1 else folder.parent / (folder.name + ".xml")
    for cluster in ET.parse(xml).iter("Cluster"):
        if (cluster.findtext("Name") or "").strip().lower() == "cameraparameters":
            fields = {node.findtext("Name"): node.findtext("Val") for node in cluster}
            values = tuple(float(fields[k]) for k in ("ExposureTime", "Gain"))
            if all(np.isfinite(v) and v > 0 for v in values):
                return values
    raise ValueError(f"No valid exposure/gain in {xml}")


def convert():
    wl, fwhm = np.loadtxt(CALIBRATION).T
    bands = np.ones(len(wl), bool) if WAVELENGTH_RANGE is None else (
        (wl >= WAVELENGTH_RANGE[0]) & (wl <= WAVELENGTH_RANGE[1]))
    files = frames(SAMPLE)
    get = reader(files)
    shape = get(files[0]).shape
    if shape[1] != len(wl) or not bands.any():
        raise ValueError("Wavelength calibration/range does not match image height")
    if NORMALIZE:
        sample_settings, bare_settings = exposure_gain(SAMPLE), exposure_gain(BARE_LIGHT)
        if exposure_gain(DARK) != sample_settings or exposure_gain(BARE_DARK) != bare_settings:
            raise ValueError("Each dark reference must match its acquisition exposure and gain")
        sample_exp, sample_gain = sample_settings
        bare_exp, bare_gain = bare_settings
        dark = dark_mean(DARK)
        bare_dark = dark_mean(BARE_DARK)
        white = frames(BARE_LIGHT)
        get_white = reader(white)
        if dark.shape != shape or bare_dark.shape != get_white(white[0]).shape:
            raise ValueError("Reference geometry must match its acquisition")
        col = BARE_COLUMN-1
        if not 0 <= col < bare_dark.shape[0] or bare_dark.shape[1] != len(wl):
            raise ValueError("Invalid bare-light stripe or spectral binning mismatch")
        stripe = slice(max(0,col-1), min(bare_dark.shape[0],col+2))
        response = sum((get_white(p)-bare_dark)[stripe].mean(axis=0) for p in white)/len(white)
        response[(response<=0)|(response>=4090)] = np.nan
        if not np.isfinite(response[bands]).any():
            raise ValueError("No valid bare-light response in selected wavelengths")
        divisor = response[bands]*(sample_exp/bare_exp)*(sample_gain/bare_gain)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    hdr, dat = Path(str(OUTPUT)+".hdr"), Path(str(OUTPUT)+".dat")
    if hdr.exists() or dat.exists():
        raise FileExistsError(f"Output already exists: {OUTPUT}")
    temp = dat.with_suffix(".dat.tmp")
    with temp.open("wb") as f:
        for p in files:
            a = get(p)
            if a.shape != shape:
                raise ValueError(f"Inconsistent frame dimensions: {p}")
            a = a[:,bands] if not NORMALIZE else np.maximum(a[:,bands]-dark[:,bands],-2)/divisor
            if NORMALIZE and SMOOTH:
                from scipy.signal import savgol_filter
                window = min(11, a.shape[-1] if a.shape[-1]%2 else a.shape[-1]-1)
                if window > 2:
                    a = savgol_filter(a,window,2,axis=-1)
            if NORMALIZE:
                valid = np.isfinite(a)
                out = np.full(a.shape,-32768,dtype="<i2")
                z = a[valid]*SCALE
                out[valid] = np.clip(np.sign(z)*np.floor(abs(z)+.5),-32767,32767)
            else:
                out = a.astype("<f4")
            out.tofile(f)  # BIP: spectra stored consecutively for each pixel
    vector = lambda a: "{" + ", ".join(map(str,a)) + "}"
    temp.replace(dat)
    hdr.write_text("\n".join([
        "ENVI", f"samples = {shape[0]}", f"lines = {len(files)}", f"bands = {bands.sum()}",
        "header offset = 0", "file type = ENVI Standard", f"data type = {2 if NORMALIZE else 4}",
        "interleave = bip", "byte order = 0", "wavelength units = Nanometers",
        f"reflectance scale factor = {SCALE if NORMALIZE else 1}",
        f"data ignore value = {'-32768' if NORMALIZE else 'NaN'}",
        "description = {" + ("Transmission fraction" if NORMALIZE else "Raw DN") + "}",
        "wavelength = "+vector(wl[bands]), "fwhm = "+vector(fwhm[bands]), ""
    ]), encoding="utf-8")
    print(hdr)
    return hdr


if __name__ == "__main__":
    convert()
