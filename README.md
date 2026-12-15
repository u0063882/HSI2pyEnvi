# HSI2pyEnvi — FX10 / FX17 transmission and reflectance conversion

Non-interactive Python 3.10 implementation of the MATLAB workflows
`matlab_src/S03_cube_creation_FX10TRANS.m` (transmission) and
`matlab_src/S02_cube_creation_FX10REFL.m` (reflectance) through ENVI export.
No plots, file pickers, waitbars, or later egg analysis.

## Quick start: prepare the data

Use the same acquisition folder layout for both modes. Keep reflectance and
transmission experiments in separate session folders so that their reference
captures and ENVI outputs cannot be mixed.

### 1. Common requirements

- Python 3.10 (64-bit) and the modules listed in `requirements.txt` (NumPy, SciPy, Pillow).
- Keep the original camera WLS files in the repository's `calibrations/FX10/`
  and `calibrations/FX17/` folders. Use the calibration belonging to your camera.
- Each sample/reference capture folder contains the original monochrome PNG
  (or TIFF) frames and its original LabVIEW acquisition XML. The XML must
  contain CameraParameters, including Model_Name, Width, Height, OffsetX,
  OffsetY, BinningHorizontal, BinningVertical, ExposureTime and Gain.
- Preserve the acquisition filenames and timestamps. Use at least two frames
  per reference (the first is discarded); record more for stable averaging.
- Record a dark reference with the same camera, geometry, spectral/spatial
  binning, exposure and gain as the sample. If settings change, record a new
  matching reference. Use a folder name beginning with `DarkRef`.
- Wait until the sample frames and XML are completely written before converting.

### 2. Reflectance — sample + dark + white target

Record a white reference of the illuminated white standard, with the same
settings as the sample and without saturation. Store it in a folder beginning
with `WhiteRef`. References can be siblings of the sample or nested inside it.

Example:

```text
D:\ReflectanceSession\
    FX10\
        TA0\
            TA0.xml
            frame0001.png
            frame0002.png
            ...
        DarkRef_TA0\
            DarkRef_TA0.xml
            frame0001.png
            ...
        WhiteRef_TA0\
            WhiteRef_TA0.xml
            frame0001.png
            ...
    FX17\
        TA0\ ...
        DarkRef_TA0\ ...
        WhiteRef_TA0\ ...
```

No response preparation or NPZ files are required. The converter finds
compatible local dark/white captures for the selected sample, choosing the
closest compatible XML creation time. It applies (sample−dark)/(white−dark).
Open `run_reflectance.py` in VS Code, edit `MEASUREMENT_FOLDER` and
`SENSOR`, and run. Leave `OUTPUT_DIR = ""` for automatic placement.

### 3. Transmission — sample + dark + fixed bare-light response

The session contains sample and sample dark captures, as in the reflectance
example, but a local white target is **not** used for normalization.

Before experiments, record the direct bare line-light (no sample in the
optical path). Use a short enough exposure to avoid saturation and record
a matching dark at those same bare-light settings. The bare-light exposure
and gain may differ from the sample; the program compensates using XML.
Use the same native spectral binning as the planned samples. Prepare one
response per sensor and spectral binning configuration.

Recommended repository layout (or use external paths in prerun.py):

```text
HSI2pyEnvi/
    calibrations/
        FX10/ *.wls
        FX17/ *.wls
    references/
        FX10/
            captures/
                WhiteRef_BareLight/   [frames + XML]
                DarkRef_BareLight/    [frames + XML]
        FX17/
            captures/
                WhiteRef_BareLight/   [frames + XML]
                DarkRef_BareLight/    [frames + XML]
    prerun.py
    run_transmission.py
    run_reflectance.py
    hsi2pyenvi.py
```

1. Open `prerun.py` and select the sensors in `SENSORS`.
2. For each sensor, set `captures_root`, the exact bare-light folder name(s)
   in `white_refs`, and optionally `dark_refs`. With `dark_refs=None`,
   matching darks are found by XML. Select the correct illuminated stripe
   using `stripe_index` (1-based; default 1).
3. Run the script. Confirm SUCCESS for each required sensor and binning mode.
   The generated response NPZ is saved under `references/<sensor>/`.
4. Keep the response and calibration files on the acquisition PC. Regenerate
   the response before an experiment when measuring new bare-light references,
   or changing spectral binning/optical setup. NPZ files are ignored by Git.
5. Record a sample and its matching sample dark in the session folder.
6. Convert the completed acquisition:

```cmd
python run_transmission.py "D:\TransmissionSession\FX10\TA0" --sensor FX10
```

The bare-light raw capture is not read during live conversion.

### 4. LabVIEW and automatic ENVI output (both modes)

Open a Python 3.10 session and use the Python Node with module
`hsi2pyenvi.py`. Pass two strings, in order: the completed
`measurement_folder` and the actual `sensor` (FX10 or FX17).

| Mode | Python Node function | Default output |
| --- | --- | --- |
| Transmission | `labview_convert_transmittance` | One unsplit ENVI pair |
| Reflectance | `labview_convert_reflectance` | One full cube |

For `D:\SessionFolder\FX10\TA0`, sensor FX10 produces
`D:\SessionFolder\FX10ENVI\TA0.hdr` and `D:\SessionFolder\FX10ENVI\TA0.dat`. Sensor FX17 routes to
`D:\SessionFolder\FX17ENVI\`, regardless of the input camera-folder name.
The supplied sensor also selects the raw acquisition folder. For example,
input `FX10/TA0` with sensor `FX17` reads `FX17/TA0` in the same session.
If that folder is missing, conversion reports its path as an error.
The output folder is created automatically. An explicit third output-directory
string is optional.

The return cluster is Boolean followed by String. On success the String
contains the absolute output HDR path(s). If references are missing or
unusable, the output is raw DN (float32), success is True, and the String
starts with WARNING. Display these warnings to the operator. False means
the export failed. Existing output files are not overwritten by default.

## Setup (online Windows development PC)

```cmd
conda activate HSI2pyEnvi
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

## Minimal standalone converter for sharing

`minimal_envi.py` is an independent transmission converter for one acquisition.
Share the script, the camera-specific native WLS calibration and the **already
prepared** response NPZ for the camera and spectral binning used. The user
supplies their sample and matching sample dark folders (frames + XML).

Edit these settings at the top of the script:

- `SAMPLE`: sample acquisition directory.
- `DARK`: matching sample dark acquisition directory.
- `RESPONSE_NPZ`: supplied bare-light response file; select the correct camera
  and binning. Its spectrum is already dark-subtracted, and it records the
  exposure/gain, wavelength and FWHM grid.
- `CALIBRATION`: matching original WLS file.
- `OUTPUT`: ENVI output file stem, without extension.
- `WAVELENGTH_RANGE`: FX10 (525, 970) or FX17 (1000, 1150), or None.
- `NORMALIZE`, `SMOOTH`, `SCALE`: processing options.

No raw bare-light capture, bare-light dark, peak detection or prerun is
needed. The script validates the response sensor and spectral grid against
the sample XML and WLS; rejects mismatched sample darks; and scales the
supplied reference using the sample/reference exposure and linear gain.
Run directly with `python minimal_envi.py` (or VS Code). It writes one full
BIP ENVI cube. With `NORMALIZE=False`, only the sample and WLS are needed
(raw float32 DN). With normalization it writes int16 and scale 1e7.
Missing or invalid normalized-mode inputs raise an error; there is no
automatic DN fallback in this standalone example. A response with a
neighboring `response*.failed.txt` marker is rejected. The header records
the response filename, acquisition and reference exposure/gain, and number
of clipped values. At scale 1e7, the largest representable positive fraction
is 0.0032767 (0.32767% transmission); if higher transmission is expected,
choose a lower SCALE deliberately. Optional SG smoothing
matches the full pipeline's finite-band local fits. No project imports;
dependencies are NumPy, Pillow, and SciPy if smoothing is enabled.

## Calibration

Python reads original two-column Specim WLS files directly (same calibration
family as `matlab_src/read_FXcalibFile.m`). The WLS is selected per
measurement or bare-light capture, using the recorded image height and
checking against XML Height and BinningVertical. No wavelength interpolation
or assumed averaging of bins is used. A nonmatching spectral ROI or missing
WLS raises a clear error.

| Vertical binning | FX10 native bands | FX17 native bands |
| --- | ---: | ---: |
| 1 | 448 | 224 |
| 2 | 224 | 112 |
| 4 | 112 | 56 |
| 8 | 56 | 28 |

FX10 uses the serial-specific `wlcal1b_3210322.wls` through
`wlcal8b_3210322.wls`, FX17 uses `wlcal1b.wls` through `wlcal8b.wls`.
The first column is wavelength in nm; the second is FWHM. The exact
native grid is compared against the corresponding saved response before
converting. No CSV or MATLAB export is required.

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

Prepare a reusable response once per sensor and spectral binning mode:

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

The saved response NPZ contains both spectral calibration and the raw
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
The script automatically selects the WLS based on the white capture and
writes the corresponding response NPZ. Existing default-grid filenames
remain `response.npz` (FX10 2b, FX17 1b). For other modes use
`response_1b.npz`, `response_2b.npz`, `response_4b.npz`, or `response_8b.npz`
as applicable. If using several binning modes, put a list of dictionaries
in REFERENCES[sensor] (one set of bare-light/compatible dark captures per
mode). Run before an acquisition series. Missing response for the requested
mode causes raw-DN fallback; a response from a different grid is never reused.
If preparation fails, the previous response for the affected mode is preserved
but marked unavailable. If the grid cannot be identified, all mode responses
for that sensor are marked unavailable until prepared again.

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
  Exclude references containing Testei; automatic batch discovery excludes measurements containing test/repeat, but explicitly supplied measurements are not excluded.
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
  degree 2) follows shifted endpoint polynomial windows; for fewer than 11
  selected bands, the window is reduced to the largest allowable odd length
  (or smoothing is skipped if the degree is not supported). Missing values
  are omitted in the fit. Exact NaN behaviour still needs MATLAB comparison.
- Transmission defaults to float32 (`single`, ENVI data type 4) and stores
  fractions with scale factor 1. Use `--datatype int16` on the batch CLI or
  `datatype="int16"` with the Python function `run_transmittance` for scaled
  int16 output (scale **1e7**, ignore value -32768, and a clipping warning).
  `run_measurement` remains a compatibility alias.
- ENVI .hdr/.dat pair in BIP interleave, little endian, wavelength and
  FWHM metadata plus processing provenance. The original MATLAB export
  interleave and full description format are not yet verified.
- Existing files are protected; use `--overwrite` intentionally.
  An invalid measurement stops the batch with a useful error; missing references trigger DN fallback.
- On Linux creation times are approximated by birthtime where available,
  otherwise ctime; production target is Windows.

## Offline batch conversion via VS Code

Open `run_batch.py`, edit the DATASETS list (sensor, parent measurement
folder, output folder), then run with F5. An output of None creates
`ENVI/` inside that dataset. Each direct sample subfolder containing
PNG/TIFF frames is processed with the same sensor settings as LabVIEW.
DarkRef/WhiteRef folders (case-insensitive), the ENVI destination,
and folders without image frames are skipped. Explicitly named test/repeat
measurements are included. The sample's matching dark and the precomputed
bare-light response are reused; missing references trigger raw-DN fallback.
Individual errors do not stop the batch. Existing files are not overwritten
unless OVERWRITE_ENVI is enabled. A final summary reports successes, warnings,
failures and number of exported cubes.

## Sensor-specific spatial splitting

Configure the original 1-based X (column) cutoff array in `SENSOR_PROFILES`
at the top of `hsi2pyenvi.py`:

- FX10: `"split_points": [350, 750]`
- FX17: `"split_points": [200, 420]`

The number of pieces is one more than the number of cuts. An empty array
or `None` in the sensor profile exports the whole cube. A single cutoff
exports two cubes; two cutoffs export three. No separate split-three
switch or split-axis input is needed for normal operation.

Every cut is the last original camera X pixel included in the preceding
piece. With no spatial cropping, FX10 [350, 750] yields columns 1–350,
351–750 and 751–end. If cropping is enabled later, both original cut
indices must lie inside the cropped width. Files are named
TA0_1.hdr/.dat, TA0_2.hdr/.dat and TA0_3.hdr/.dat (unsplit: TA0.hdr/.dat).
Each output retains its own dimensions, original-coordinate crop metadata,
wavelength grid, FWHM and scale. No full cube is allocated.

The VS Code test, CLI and LabVIEW entry points use these same settings.

## Automatic conversion after acquisition (LabVIEW)

After the camera has finished writing all PNG/TIFF frames and its XML,
pass the full path of the new measurement folder (e.g. D:/SessionFolder/FX10/TA0)
to `labview_convert_transmittance` in `hsi2pyenvi.py`.

```python
labview_convert_transmittance(measurement_folder, sensor="", output_dir="")
```

Only the first argument is required. The sensor is inferred from XML
Model_Name (FX10/FX17). For a session path `SessionFolder/FX10/TA0`
or `SessionFolder/FX17/TA0`, the default destination is
`SessionFolder/<sensor>ENVI`, determined by the supplied sensor, not the
input camera-folder name. The source acquisition is read from the selected
sensor folder. Its XML camera must match the selected sensor. For other folder layouts,
the legacy sibling ENVI default is retained. An explicit output_dir overrides
the default. LabVIEW only needs to pass measurement_folder and sensor.
A missing output directory is created automatically, including parent directories.
LabVIEW writes one unsplit pair. The transmission CLI accepts `--split-three` or explicit `--split-points` to request splitting.
Dark reference matching uses the measurement parent, including the
measurement's own nested DarkRef folders. A missing precomputed sensor response
triggers DN fallback. The function processes only this acquisition, returns
(Boolean, newline-separated HDR paths or error string), and does not overwrite
existing files. The batch function below remains available.

For an external process (System Exec.vi), use:

```cmd
C:\Python310\python.exe run_transmission.py "D:\SessionFolder\FX10\TA0" --sensor FX10
```

Exit code 0 means success; 1 means failure. The Python Node is preferred
if the caller needs the Boolean/String cluster directly.

### Inspect arguments from LabVIEW

Keep the Python Node module path set to `hsi2pyenvi.py` and select the function
`run_test`. Wire the same positional inputs as for either conversion function:
`measurement_folder`, `sensor`, and optionally `output_dir`. Configure the
return type as the same **Boolean, String** cluster used by the converters.
Unbundle the String and wire it to a One Button Dialog. The Boolean is True
when the diagnostic returns. The message
lists the argument names, Python types, and values. Quotes and escapes make
empty strings, whitespace, and line breaks visible. A doubled backslash in the
display represents one backslash in the received path. Omitted optional inputs
appear with their default value, `''`. The report also shows the planned `.dat` and `.hdr` paths. The diagnostic writes no files.

## LabVIEW 2024 Q1

For **batch transmission** only, use Open Python Session (3.10), then Python Node with module path
`hsi2pyenvi.py`, function `labview_run`. Supply three required arguments:

1. sensor (String: FX10 or FX17)
2. root (String)
3. output_dir (String)

Return type cluster in order Boolean, String. On success the string
contains absolute ENVI header paths separated by newlines, preceded by any
raw-DN fallback warnings. On failure
it contains the exception type and message. Use a distinct output folder.
The function is synchronous and does not use a GUI.

## Validation

Synthetic tests cover fixed-response preparation and reuse without raw captures, sensor isolation, matching, outlier removal, numeric normalization,
cropping, ENVI interleave/metadata, overwrite protection, quantization,
and SG smoothing. All eight native WLS files and both sensors at 1/2/4/8 vertical
binning are exercised in synthetic mixed-mode batch tests. Additional real
binned acquisitions are still needed to verify parity with the MATLAB workflow.

Review note: MATLAB createCorrIm currently assigns avgLineIntensity(:,i)
after the frame loop, but checks column 1. Python implements the intended
median/MAD rejection of per-frame means; results can differ when anomalous
dark frames are present. The S03 sample saturation threshold is unset
when spectralcalib is empty, as in the tested MATLAB workflow; only the
bare-light response validity threshold is applied. Neither is changed
by the automatic WLS selection.










## Reflectance conversion (MATLAB S02, LabVIEW)

Use the same `hsi2pyenvi.py` Python module, but select function
`labview_convert_reflectance` in the Python Node instead of
`labview_convert_transmittance`. The two input strings (measurement_folder, sensor) and output cluster
(Boolean, String) are unchanged; output_dir is an optional override:

```python
labview_convert_reflectance(measurement_folder, sensor, output_dir="")
```

The measurement folder contains the sample PNG/TIFF frames and acquisition XML.
Matching DarkRef* and WhiteRef* folders are searched beside the measurement or
inside it. References must match the camera settings (including gain, exposure
and binning); the closest matching references in XML creation time are used.
The Testei references are excluded, as in S02. The first reference frame is
discarded and outlier frames rejected before averaging. Reflectance is computed
pixel by pixel as (sample - dark) / (white - dark), clipped below -2, smoothed
with Savitzky-Golay (11 bands, degree 2), and exported as BIP ENVI float32
(`single`, scale factor 1) by default. Zero denominators are invalid. To use
scaled int16 output in Python, pass `datatype="int16"` to `run_reflectance`.
That mode uses scale 10000, ignore value -32768, and a clipping warning. All native wavelengths
are retained; spectral binning calibration is automatic. No response.npz or
prerun is required.

For live reflectance, the full spatial field is retained without splitting,
rather than S02's historical X crop 250–750. Optional X splitting is available
in Python with `split_points=[350, 750]` (FX10) or `split_points=[200, 420]`
(FX17); one cut produces two pieces. None or [] produces one cube.
Transmission defaults are unchanged. For an exact S02-style spatial crop, call Python directly:
`run_reflectance(folder, "FX10", output_dir, x_range=(250, 750), split_points=[])`.
An empty output directory string defaults to SessionFolder/<sensor>ENVI,
created automatically (same routing as transmission). Missing/unusable white or dark references produce
unmodified float32 DN cubes and a WARNING message with success=True.
Actual processing errors return False and an error message.

To test without LabVIEW, edit the three settings at the top of
`run_reflectance.py` and run it in VS Code. No new dependencies.
