import tempfile
import shutil
import unittest
from pathlib import Path

import numpy as np
from PIL import Image
from hsi2pyenvi import run, quantize, smooth_spectral, resolve_range, match_references, prepare_response, run_sensor, load_response, read_calibration, sensor_calibration


class PipelineTests(unittest.TestCase):
    def test_full_pipeline(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "FX10"
            root.mkdir()
            wavelengths = np.arange(520, 981, 40)
            n = len(wavelengths)
            cal_root = Path(tmp) / "calibrations"
            calibration = sensor_calibration("FX10", cal_root)
            calibration.parent.mkdir(parents=True)
            calibration.write_text("".join(f"{w} 5\n" for w in wavelengths))
            calibration17 = sensor_calibration("FX17", cal_root)
            calibration17.parent.mkdir(parents=True)
            shutil.copyfile(calibration, calibration17)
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

            # Prepare a fixed response from a separate reference folder, then
            # remove the raw captures: runtime uses the response.npz and native WLS.
            ref_root = Path(tmp) / "references"
            ref_folder = ref_root / "FX10"
            captures = ref_folder / "captures"
            captures.mkdir(parents=True)
            for name in ("WhiteRef_light", "DarkRef_light"):
                shutil.move(root / name, captures / name)
            fixed = prepare_response("FX10", reference_root=ref_root, calibration_root=cal_root,
                                     white_refs=("WhiteRef_light",))
            self.assertTrue(fixed.exists())
            external_reference_root = Path(tmp) / "external_responses"
            external = prepare_response("FX10", reference_root=external_reference_root,
                                        calibration_root=cal_root, captures_root=captures,
                                        white_refs=("WhiteRef_light",))
            self.assertTrue(external.is_file())
            self.assertEqual(Path(load_response("FX10", external)[3]),
                             captures / "WhiteRef_light")
            # Independently prepare an FX17 response with half the bare-light DN.
            fx17_folder = ref_root / "FX17"
            shutil.copytree(ref_folder, fx17_folder, ignore=shutil.ignore_patterns("response.npz"))
            for xml in fx17_folder.rglob("*.xml"):
                xml.write_text(xml.read_text().replace("FX10", "FX17"))
            for image in (fx17_folder / "captures" / "WhiteRef_light").glob("*.tif"):
                with Image.open(image) as im:
                    signal = np.asarray(im).astype(np.int32)
                Image.fromarray((100 + (signal-100)//2).astype(np.uint16)).save(image)
            fx17_response = prepare_response("FX17", reference_root=ref_root, calibration_root=cal_root)
            self.assertTrue(fx17_response.exists())
            shutil.rmtree(fx17_folder / "captures")
            shutil.rmtree(captures)
            out2 = Path(tmp) / "fixed_envi"
            paths2 = run_sensor("FX10", root, out2, reference_root=ref_root, calibration_root=cal_root,
                                x_range=(2,6), y_range=(2,-1),
                                wavelength_range=(550,950), apply_savgol=False)
            self.assertEqual(len(paths2), 1)
            self.assertIn("calibrationfile: " + str(calibration), paths2[0].read_text())
            self.assertIn("response_file: " + str(fixed), paths2[0].read_text())
            np.testing.assert_array_equal(np.fromfile(out2 / "sample.dat", dtype="<i2"), raw)
            with self.assertRaises(ValueError):
                load_response("FX17", fixed)
            with self.assertRaises(ValueError):
                run_sensor("FX17", root, out2, reference_root=ref_root, calibration_root=cal_root)
            root17 = Path(tmp) / "FX17"
            shutil.copytree(root, root17)
            for xml in root17.rglob("*.xml"):
                xml.write_text(xml.read_text().replace("FX10", "FX17"))
            out17 = Path(tmp) / "fx17_envi"
            run_sensor("FX17", root17, out17, reference_root=ref_root, calibration_root=cal_root,
                       x_range=(2,6), y_range=(2,-1), wavelength_range=(550,950),
                       apply_savgol=False)
            np.testing.assert_array_equal(np.fromfile(out17 / "sample.dat", dtype="<i2"), 5000)
            calibration.write_text("".join(f"{w+1} 5\n" for w in wavelengths))
            with self.assertRaisesRegex(ValueError, "grid differs"):
                run_sensor("FX10", root, out2, reference_root=ref_root,
                           calibration_root=cal_root)

    def test_native_camera_calibrations(self):
        for sensor, expected in (("FX10", 398.75), ("FX17", 936.36)):
            wl, fwhm = read_calibration(sensor_calibration(sensor))
            self.assertEqual(len(wl), 224)
            self.assertEqual(wl[0], expected)
            self.assertTrue(np.all(np.diff(wl) > 0))
            self.assertTrue(np.all(fwhm > 0))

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
