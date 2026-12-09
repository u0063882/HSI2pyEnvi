# HSI2pyEnvi — FX10 transmission conversion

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

The MATLAB source calls `read_FXcalibFile` and `HC2hypercube`, which are
not yet in the repository. Until the original WLS format is verified,
provide an explicit CSV in the original spectral-row order, with one row
for each raw frame spectral row, columns `wavelength_nm,fwhm_nm`.
Export the actual MATLAB calibration (not an approximate linear grid):

```matlab
cal = read_FXcalibFile('FX10');
T = table(cal.wavelength_nm(:),cal.fwhm_nm(:), ...
    'VariableNames',{'wavelength_nm','fwhm_nm'});
writetable(T,'FX10_calibration.csv');
```

The raw images must be monochrome TIFF or PNG; for 16-bit PNG the sBIT
chunk, if present, supplies the significant-bit correction. Without sBIT
the values are assumed already in camera DN. TIFF offset detection follows
the MATLAB first-frame minimum > 32768 test. Verify these assumptions with
real data, especially any PNG without sBIT. 

## Run (no interaction)

```cmd
python hsi2pyenvi.py "D:\MOBA\MOBA_F10X_TRANSMITTANCE_4COLS\FX10" "D:\MOBA\FX10_PYTHON_ENVI" "FX10_calibration.csv"
```

For a first comparison, restrict to one measurement using
`--measurements GROEN14` (replace with its actual folder name).
Run `python hsi2pyenvi.py --help` for all options.

Defaults match S03:

- Match XML camera model, width, height, offsets, binning, exposure and gain;
  use closest creation time (on Windows) for sample dark references.
  Exclude references containing Testei and measurements containing test/repeat.
- Bare-light captures WhiteRef_GROEN14_2018253555 and
  WhiteRef_GROEN14_2018527854, first detected stripe, first alphabetical
  compatible dark for bare-light capture. Override with `--white-refs` and
  `--stripe-index`. An absent bare-light dark gives a warning as in MATLAB.
- Read images in numeric filename order; drop the first dark frame; reject
  dark frames using median +/- 3 scaled MAD; average the remaining darks.
- MATLAB inclusive 1-based crops X=[170 600], Y=[5 -50] (last 50 excluded),
  wavelength 525–970 nm. Scale dark-subtracted bare-light DN by relative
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
  An invalid measurement/missing dark stops the batch with a useful error.
- On Linux creation times are approximated by birthtime where available,
  otherwise ctime; production target is Windows.

## LabVIEW 2024 Q1

Use Open Python Session (3.10), then Python Node with module path
`hsi2pyenvi.py`, function `labview_run`. Supply four arguments:

1. root (String)
2. output_dir (String)
3. calibration_file (String)
4. stripe_index (I32, normally 1)

Return type cluster in order Boolean, String. On success the string
contains absolute ENVI header paths separated by newlines. On failure
it contains the exception type and message. Use a distinct output folder.
The function is synchronous and does not use a GUI.

## Validation

Synthetic tests cover matching, outlier removal, numeric normalization,
cropping, ENVI interleave/metadata, overwrite protection, quantization,
and SG smoothing. Real FX10 data and the original calibration reader
are still needed to verify numerical parity with MATLAB.
