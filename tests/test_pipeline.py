import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image
from hsi2pyenvi import run, quantize, smooth_spectral, resolve_range, match_references


class PipelineTests(unittest.TestCase):
    def test_full_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "FX10"
            root.mkdir()
            wavelengths = np.arange(520, 981, 40)
            n = len(wavelengths)
            calibration = Path(tmp) / "cal.csv"
            calibration.write_text("wavelength_nm,fwhm_nm\n" +
                                   "".join(f"{w},5\n" for w in wavelengths))
            fields = dict(Model_Name="FX10", Width=8, Height=n, OffsetX=0, OffsetY=0,
                          BinningHorizontal=1, BinningVertical=1, Gain=1)
            def capture(name, exposure, frames):
                p = root / name
                p.mkdir()
                xml = "<Cluster><Name>CameraParameters</Name>" + "".join(
                    f"<String><Name>{k}</Name><Val>{v}</Val></String>"
                    for k,v in dict(fields, ExposureTime=exposure).items()) + "</Cluster>"
                (p / (name + ".xml")).write_text(xml)
                for j, a in enumerate(frames):
                    Image.fromarray(a.astype(np.uint16)).save(p / f"frame{j}.tif")
            d = np.full((n,8), 100)
            capture("DarkRef_sample", 2, [d*0, d, d, d*5, d])
            capture("DarkRef_light", 1, [d*0, d, d])
            white = d.copy()
            white[:, 2:5] += 2000
            capture("WhiteRef_light", 1, [white, white])
            a = d + 1  # transmission 1/4000, int16 2500
            capture("sample", 2, [a]*5)
            capture("repeat_ignored", 2, [a]*5)
            out = Path(tmp) / "ENVI"
            self.assertEqual(len(match_references(root, exclude_measurements=("repeat",))), 1)
            paths = run(root, out, calibration, white_refs=("WhiteRef_light",),
                        x_range=(2,6), y_range=(2,-1), wavelength_range=(550,950),
                        apply_savgol=False)
            self.assertEqual(len(paths),1)
            raw = np.fromfile(out / "sample.dat", dtype="<i2")
            self.assertEqual(raw.size, 3*5*10)
            np.testing.assert_array_equal(raw, 2500)
            header = paths[0].read_text()
            self.assertIn("reflectance scale factor = 10000000.0", header)
            self.assertIn("interleave = bip", header)
            self.assertIn("samples = 5", header)
            self.assertIn("lines = 3", header)
            with self.assertRaises(FileExistsError):
                run(root, out, calibration, white_refs=("WhiteRef_light",),
                    x_range=(2,6), y_range=(2,-1), wavelength_range=(550,950),
                    apply_savgol=False)

    def test_rounding(self):
        a, n = quantize(np.array([.5,-.5,np.nan,40000,-40000]), 1)
        np.testing.assert_array_equal(a, [1,-1,-32768,32767,-32767])
        self.assertEqual(n, 2)

    def test_smooth(self):
        x = np.arange(15, dtype=float)
        a = (x*x+2*x+1)[None,:]
        np.testing.assert_allclose(smooth_spectral(a), a, atol=1e-10)
        b = a.copy()
        b[0,3] = np.nan
        np.testing.assert_allclose(smooth_spectral(b), a, atol=1e-10)
        self.assertEqual(resolve_range((5,-50), 100), slice(4,50))


if __name__ == "__main__":
    unittest.main()
