# HSI2pyEnvi — FX10 / FX17 transmission conversion

Non-interactive Python 3.10 implementation of
`matlab_src/S03_cube_creation_FX10TRANS.m` through ENVI export.
No plots, file pickers, waitbars, or later egg analysis.

## Setup (online Windows development PC)

```cmd
conda activate HSI2pyEnvi
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

## Calibration

Python reads the original two-column, whitespace-delimited Specim WLS
files directly, following `matlab_src/read_FXcalibFile.m`:

- FX10: `calibrations/FX10/wlcal2b_3210322.wls`
- FX17: `calibrations/FX17/wlcal1b.wls`

The first column is wavelength in nm and the second is FWHM in nm.
Both files contain 224 bands; row order is preserved. No CSV or MATLAB
export is required. These exact files are selected by `SENSOR_PROFILES`.
The calibration grid is checked against the saved bare-light response
before converting; if it changes, regenerate the response.

The raw images must be monochrome TIFF or PNG; for 16-bit PNG the sBIT
chunk, if present, supplies the significant-bit correction. Without sBIT
the values are assumed already in camera DN. TIFF offset detection follows
the MATLAB first-frame minimum > 32768 test. Verify these assumptions with
real data, especially any PNG without sBIT. 

## Fixed sensor response (one-time setup)

The sensor-specific folders are hard-coded relative to the Python module:
`references/FX10` and `references/FX17`. Place the corresponding raw bare
line-light and matching dark captures under its `captures/` subdirectory.
The wavelength calibration is read automatically from `calibrations/`.
See [references/README.md](references/README.md).

Prepare a reusable response once per sensor:

```cmd
python hsi2pyenvi.py prepare-response FX10
python hsi2pyenvi.py prepare-response FX17 --white-refs WhiteRef_actual_name
```

The FX10 white names and stripe 1 match S03. For FX17, set the actual capture
names and sensor settings in `SENSOR_PROFILES` at the top of
`hsi2pyenvi.py`; until then, preparation auto-detects only a single
unambiguous WhiteRef, and conversion defaults to all spatial pixels
with a fixed 1000–1150 nm wavelength crop. Use `--stripe-index` during preparation if necessary.
A matching dark capture is mandatory for the new preparation command.

The saved `response.npz` contains both spectral calibration and the raw
dark-subtracted divisor, exposure and gain; it is not peak normalized.
The original captures are not read during conversion. The NPZ and the native WLS file are
needed on the offline PC (along with the sample's own dark references).
Raw reference captures and generated NPZ files are local and not tracked
in Git by default; the native WLS files are already in the repository.

## Prerun before experiments

Open `prerun.py` in VS Code and edit `SENSORS` and `REFERENCES`.
Set the bare-light capture folder and matching dark folder(s) for each
camera; paths may be absolute or relative to `captures_root`. If
`dark_refs` is None, compatible darks are found by XML instead.
The script writes `references/FX10/response.npz` and/or
`references/FX17/response.npz`, preserving wavelength grid, raw response
counts and XML exposure/gain. Run once before an acquisition series.
If preparation fails, the previous NPZ is preserved but marked unavailable
until successful preparation, so it cannot silently normalize new data.

## Fail-safe conversion

If the bare-light response is absent/unavailable or no compatible sample
dark is available, conversion still generates ENVI files using white=1
and dark=0. Spatial/wavelength crops and optional splits are preserved.
The fallback data are raw decoded DN, stored as float32 (ENVI data type 4)
with scale factor 1, no clipping or Savitzky–Golay smoothing. This preserves
the full unsigned 16-bit DN range exactly. Headers explicitly record
`normalization_status: raw_dn`, `data_units: DN` and the warning reason.
The LabVIEW Boolean is True when the files are successfully generated;
the returned string begins with WARNING and then lists the output paths.
Show this warning even when the Boolean is True. False still indicates
a genuine failed export (e.g. invalid sample XML or write error).
Calibration mismatches and wrong-sensor response files are errors rather
than silently using a misleading calibration.

## Run from VS Code

Open `run_test.py` and change the settings at the top:
`SENSOR`, `MEASUREMENT`, `OUTPUT_DIR`, and `REFERENCE_CAPTURES`.
The example is configured for BLAUW10. Run with F5 or Ctrl+F5.
By default, `REBUILD_RESPONSE = True` regenerates the response on every
test run from the original capture folders directly. Ensure the raw white/dark
references are available on the offline PC. Set `REBUILD_RESPONSE = False`
to reuse a precomputed response. The CLI convert and LabVIEW entry point
continue to use the fixed response.
`OVERWRITE_ENVI = True` permits replacing an existing output cube.

The same options remain available through the CLI, including
`prepare-response FX10 --captures-root PATH` for external reference captures.

## Run (no interaction)

```cmd
python hsi2pyenvi.py convert FX10 "D:\MOBA\MOBA_F10X_TRANSMITTANCE_4COLS\FX10" "D:\MOBA\FX10_PYTHON_ENVI"
```

For a first comparison, restrict to one measurement using
`--measurements GROEN14` (replace with its actual folder name).
Run `python hsi2pyenvi.py convert --help` for all options. Use FX17 instead of FX10 for the second sensor.

Current sensor defaults retain the full spatial acquisition:

- Match XML camera model, width, height, offsets, binning, exposure and gain;
  use closest creation time (on Windows) for sample dark references.
  Exclude references containing Testei and measurements containing test/repeat.
- Bare-light captures WhiteRef_GROEN14_2018253555 and
  WhiteRef_GROEN14_2018527854, first detected stripe, first alphabetical
  compatible dark for bare-light capture. Override with `--white-refs` and
  `--stripe-index`. An absent bare-light dark gives a warning as in MATLAB.
- Read images in numeric filename order; drop the first dark frame; reject
  dark frames using median +/- 3 scaled MAD; average the remaining darks.
- No spatial cropping by default (all X columns and Y scan lines). The optional
  X/Y crops remain MATLAB inclusive, 1-based. FX10 wavelength 525–970 nm;
  FX17 uses 1000–1150 nm. Both spectral ranges
  are fixed sensor settings, not inferred from the reference. Scale dark-subtracted bare-light DN by relative
  exposure and linear gain, and divide the dark-subtracted sample by it.
  Clamp sample minus dark to -2 before division.
- Invalid bare response <=0 or >=4090 becomes NaN. SG smoothing (11 bands,
  degree 2) follows shifted endpoint polynomial windows; missing values
  are omitted in the fit. Exact NaN behaviour still needs MATLAB comparison.
- Write fraction of direct light, not percent. int16 scale **1e7**,
  reserved ignore value -32768, round halves away from zero, warn about
  clipping to [-32767,32767]. Use `--datatype single` for float32 data.
- ENVI .hdr/.dat pair in BIP interleave, little endian, wavelength and
  FWHM metadata plus processing provenance. The original MATLAB export
  interleave and full description format are not yet verified.
- Existing files are protected; use `--overwrite` intentionally.
  An invalid measurement stops the batch with a useful error; missing references trigger DN fallback.
- On Linux creation times are approximated by birthtime where available,
  otherwise ctime; production target is Windows.

## Optional spatial split

The split is made after the configured X/Y crop and spectral processing.
In `run_test.py`, set `SPLIT_POINTS` to zero, one or two strictly increasing
integer cut positions in the cropped HC. Each cut is the last 1-based
pixel/line in its preceding piece. `SPLIT_AXIS` is X (columns, default) or
Y (scan lines). `None` or an empty array means no split.

For sensor-specific three-egg splitting, set `SPLIT_THREE = True`
and leave `SPLIT_POINTS = None`. The presets split along X at original
camera column indices (FX10: 350, 750; FX17: 200, 420), even if a crop
is later specified. Both cuts must be inside the selected X range.
The default `SPLIT_THREE = False` plus empty cuts still exports one cube.
CLI: `--split-three`.

For example, a cropped width of 431 pixels:

- `None` or `[]`: BLAUW10.hdr/.dat, unchanged.
- `[200]`: BLAUW10_1 (columns 1–200), BLAUW10_2 (201–431).
- `[140,280]`: BLAUW10_1 (1–140), BLAUW10_2 (141–280),
  BLAUW10_3 (281–431).

Each output keeps the same wavelengths, FWHM and scale, but its dimensions
and Xrange/Yrange metadata describe that piece in original coordinates.
All selected pixels are preserved exactly once. No full cube is allocated.
The CLI equivalent is `convert FX10 ROOT OUTPUT --split-points 140 280 --split-axis X`.

## Automatic conversion after acquisition (LabVIEW)

After the camera has finished writing all PNG/TIFF frames and its XML,
pass the full path of the new measurement folder (e.g. D:/Measurements/TA0)
to `labview_convert_measurement` in `hsi2pyenvi.py`.

```python
labview_convert_measurement(measurement_folder, sensor="", output_dir="",
                            split_points=None, split_axis="X", split_three=False)
```

Only the first argument is required. The sensor is inferred from XML
Model_Name (FX10/FX17), and the default output is a sibling ENVI folder.
Dark reference matching uses the measurement parent, including the
measurement's own nested DarkRef folders. A missing precomputed sensor response
triggers DN fallback. The function processes only this acquisition, returns
(Boolean, newline-separated HDR paths or error string), and does not overwrite
existing files. The batch function below remains available.

For an external process (System Exec.vi), use:

```cmd
C:\Python310\python.exe run_latest.py "D:\Measurements\TA0"
```

Exit code 0 means success; 1 means failure. The Python Node is preferred
if the caller needs the Boolean/String cluster directly.

## LabVIEW 2024 Q1

Use Open Python Session (3.10), then Python Node with module path
`hsi2pyenvi.py`, function `labview_run`. Supply three required arguments and optionally the split array and axis:

1. sensor (String: FX10 or FX17)
2. root (String)
3. output_dir (String)
4. split_points (1D I32 array, optional; empty = no split)
5. split_axis (String, optional; X by default or Y)
6. split_three (Boolean, optional; True selects the sensor presets, leave split_points empty)

Return type cluster in order Boolean, String. On success the string
contains absolute ENVI header paths separated by newlines, preceded by any
raw-DN fallback warnings. On failure
it contains the exception type and message. Use a distinct output folder.
The function is synchronous and does not use a GUI.

## Validation

Synthetic tests cover fixed-response preparation and reuse without raw captures, sensor isolation, matching, outlier removal, numeric normalization,
cropping, ENVI interleave/metadata, overwrite protection, quantization,
and SG smoothing. The two actual camera WLS files are also tested. Real FX10/FX17
acquisition data are still needed to verify numerical parity with MATLAB.





