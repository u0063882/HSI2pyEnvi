import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from PIL import Image

from hsi2pyenvi import run_reflectance, labview_convert_reflectance, SENSOR_PROFILES


class ReflectanceTests(unittest.TestCase):
    def test_reflectance_labview_and_missing_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cal = root / "calibrations" / "FX10"
            cal.mkdir(parents=True)
            (cal / "wlcal2b_3210322.wls").write_text(
                "".join(f"{400+i*70} 5\n" for i in range(11)))
            fields = dict(Model_Name="FX10", Width=6, Height=11,
                          OffsetX=0, OffsetY=0, BinningHorizontal=1,
                          BinningVertical=2, Gain=1, ExposureTime=10)

            def capture(path, frames, **overrides):
                path.mkdir()
                xml = "<Cluster><Name>CameraParameters</Name>" + "".join(
                    f"<String><Name>{k}</Name><Val>{v}</Val></String>"
                    for k, v in (fields | overrides).items()) + "</Cluster>"
                (path / (path.name + ".xml")).write_text(xml)
                for i, a in enumerate(frames):
                    Image.fromarray(a.astype(np.uint16)).save(path / f"frame{i}.tif")

            dark = np.full((11, 6), 100)
            white = dark + np.arange(1, 7) * 400
            sample = dark + (white-dark) // 4
            camera_dir = root / "FX10"
            camera_dir.mkdir()
            folder = camera_dir / "TA0"
            capture(folder, [sample]*3)
            capture(camera_dir / "DarkRef", [dark*0, dark, dark])
            capture(folder / "WhiteRef", [white*0, white, white])
            capture(camera_dir / "WhiteRef_wrong", [white]*3, ExposureTime=20)
            out = root / "FX10ENVI"
            with patch("hsi2pyenvi.CALIBRATION_ROOT", root / "calibrations"), \
                    patch.dict(SENSOR_PROFILES["FX10"], {"split_points": [2, 4]}):
                ok, msg = labview_convert_reflectance(str(root / "FX17" / "TA0"), "FX10")
                self.assertTrue(ok, msg)
                hdr = out / "TA0.hdr"
                self.assertIn("samples = 6", hdr.read_text())
                self.assertIn("data type = 4", hdr.read_text())
                np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"), dtype="<f4"), 0.25)
                split_out = root / "split"
                run_reflectance(folder, "FX10", split_out, split_points=[2, 4], datatype="int16")
                for i in range(1, 4):
                    hdr = split_out / f"TA0_{i}.hdr"
                    self.assertIn("normalization_status: reflectance", hdr.read_text())
                    self.assertIn("reflectance scale factor = 10000.0", hdr.read_text())
                    self.assertIn("bands = 11", hdr.read_text())
                    self.assertIn("WIC: 1", hdr.read_text())
                    data = np.fromfile(hdr.with_suffix(".dat"), dtype="<i2")
                    self.assertEqual(data.size, 3*2*11)
                    np.testing.assert_array_equal(data, 2500)
                paths = run_reflectance(folder, "FX10", root / "unsplit",
                                       split_points=[], x_range=(2, 5))
                self.assertEqual(len(paths), 1)
                self.assertIn("samples = 4", paths[0].read_text())
                (folder / "WhiteRef").rename(folder / "unused_white")
                with self.assertWarnsRegex(UserWarning, "white reference"):
                    ok, msg = labview_convert_reflectance(str(folder), "FX10",
                                                          str(root / "raw"))
                self.assertTrue(ok, msg)
                self.assertIn("WARNING:", msg)
                hdr = root / "raw" / "TA0.hdr"
                self.assertIn("normalization_status: raw_dn", hdr.read_text())
                raw = np.fromfile(hdr.with_suffix(".dat"), dtype="<f4").reshape(3,6,11)
                np.testing.assert_array_equal(raw, np.broadcast_to(sample.T, raw.shape))
                self.assertFalse(labview_convert_reflectance(str(root / "missing"))[0])


if __name__ == "__main__":
    unittest.main()
