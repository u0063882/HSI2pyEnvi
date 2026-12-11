import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from PIL import Image
import minimal_envi
from hsi2pyenvi import run, prepare_response


class MinimalConverterTests(unittest.TestCase):
    def make_capture(self, root, name, data, exposure=1, gain=1, **overrides):
        folder = root / name
        folder.mkdir()
        if isinstance(data, np.ndarray):
            data = [data]*3
        height, width = data[0].shape
        fields = dict(Model_Name="FX10", Width=width, Height=height,
                      OffsetX=0, OffsetY=0, BinningHorizontal=1,
                      BinningVertical=2, ExposureTime=exposure, Gain=gain)
        fields.update(overrides)
        (folder / (name+".xml")).write_text(
            "<Cluster><Name>CameraParameters</Name>" + "".join(
                f"<String><Name>{k}</Name><Val>{v}</Val></String>" for k,v in fields.items())
            + "</Cluster>")
        for i, frame in enumerate(data):
            Image.fromarray(frame.astype(np.uint16)).save(folder/f"{i}.tiff")
        return folder

    def test_frame_order_and_png_significant_bits(self):
        from PIL.PngImagePlugin import PngInfo
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = np.array([[16, 32], [48, 64]], dtype=np.uint16)
            info = PngInfo()
            info.add(b"sBIT", bytes([12]))
            for name in ("frame10.png", "frame2.png"):
                Image.fromarray(raw).save(root/name, pnginfo=info)
            Image.fromarray(raw).save(root/"frame1.tiff")
            files = minimal_envi.frames(root)
            self.assertEqual([p.name for p in files], ["frame2.png", "frame10.png"])
            np.testing.assert_array_equal(minimal_envi.read(files[0]), [[1,3],[2,4]])

    def test_raw_and_transmission(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            a = np.full((12,8),100,dtype=np.uint16)
            cal = root/"cal.wls"
            np.savetxt(cal,np.c_[np.arange(12)+600,np.ones(12)])
            response_file = root/"response.npz"
            np.savez(response_file, sensor="FX10", wavelength_nm=np.arange(12)+600,
                     fwhm_nm=np.ones(12), response_dn=np.full(12,2000.),
                     exposure=1, gain=1, calibration_file="wlcal2b_3210322.wls")
            options = dict(SAMPLE=self.make_capture(root,"sample",a+1,2),
                           DARK=self.make_capture(root,"DarkRef_sample",a,2),
                           RESPONSE_NPZ=response_file,
                           CALIBRATION=cal, WAVELENGTH_RANGE=None, SMOOTH=True)
            with patch.multiple(minimal_envi, **options, NORMALIZE=True, OUTPUT=root/"normalized"):
                hdr = minimal_envi.convert()
                np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"),"<i2"),2500)
                self.assertIn("reflectance scale factor = 10000000.0",hdr.read_text())
            with patch.multiple(minimal_envi, **options, NORMALIZE=True,
                                OUTPUT=root/"clipped", SCALE=1e10):
                with self.assertWarnsRegex(UserWarning,"Clipped"):
                    hdr = minimal_envi.convert()
                np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"),"<i2"),32767)
            with patch.multiple(minimal_envi, **options, NORMALIZE=False, OUTPUT=root/"raw"):
                hdr = minimal_envi.convert()
                np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"),"<f4"),101)
                self.assertIn("data type = 4",hdr.read_text())

    def test_numerical_parity_with_production(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            n, width = 15, 8
            wl = 500+np.arange(n)*30
            cal_root = root/"calibrations"
            cal = cal_root/"FX10"/"wlcal2b_3210322.wls"
            cal.parent.mkdir(parents=True)
            np.savetxt(cal,np.c_[wl,np.linspace(4,6,n)])
            dark = np.arange(n)[:,None] + np.arange(width)[None,:] + 100
            bare_dark = dark + 20
            response = 1000 + np.arange(n)*100
            response[5] = 0
            response[9] = 4090
            white = bare_dark.copy()
            white[:,2:5] += response[:,None]
            sample_frames = [dark + np.arange(width)[None,:] + i - 3 for i in range(3)]
            sample = self.make_capture(root,"TA0", sample_frames, 2, 2)
            d = self.make_capture(root,"DarkRef_sample", [dark*0,dark,dark,dark+1000,dark], 2, 2)
            w = self.make_capture(root,"WhiteRef_bare", white, 1, 1)
            bd = self.make_capture(root,"DarkRef_bare", [bare_dark*0,bare_dark,bare_dark], 1, 1)
            response_file = prepare_response("FX10", reference_root=root/"references",
                                             calibration_root=cal_root, captures_root=root,
                                             white_refs=[w.name])
            opts = dict(SAMPLE=sample,DARK=d,RESPONSE_NPZ=response_file,
                        CALIBRATION=cal,WAVELENGTH_RANGE=(530,890),NORMALIZE=True)
            for smoothing in (False,True):
                with patch.multiple(minimal_envi, **opts, SMOOTH=smoothing, OUTPUT=root/f"minimal_{smoothing}"):
                    hdr = minimal_envi.convert()
                full = run(root, root/f"full_{smoothing}", cal,
                           white_refs=(w.name,), wavelength_range=(530,890),
                           x_range=(1,8), y_range=(1,3), apply_savgol=smoothing,
                           measurements=[sample.name])
                actual = np.fromfile(hdr.with_suffix(".dat"),"<i2")
                np.testing.assert_array_equal(actual,np.fromfile(full[0].with_suffix(".dat"),"<i2"))
                self.assertEqual(actual.size,3*8*13)
                if not smoothing:
                    # Wavelength indexes 5 and 9 map to cropped indexes 4 and 8.
                    cube = actual.reshape(3,8,13)
                    np.testing.assert_array_equal(cube[:,:,[4,8]],-32768)
                    self.assertEqual(cube[0,0,0],-4545)  # -2/(1100*4)*1e7
            # The supplied response is sufficient even after raw bare captures are removed.
            import shutil
            shutil.rmtree(w)
            shutil.rmtree(bd)
            with patch.multiple(minimal_envi, **opts, SMOOTH=True, OUTPUT=root/"npz_only"):
                hdr = minimal_envi.convert()
            np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"),"<i2"),
                                          np.fromfile(root/"full_True"/"TA0.dat","<i2"))
            # Reject incorrect sensor or calibration, rather than silently normalizing.
            with np.load(response_file, allow_pickle=False) as data:
                fields = dict(data)
            for name, changes, error in (
                ("wrong_sensor", {"sensor":"FX17"}, "Response sensor"),
                ("wrong_grid", {"wavelength_nm":wl+1}, "spectral grids"),
                ("wrong_binning", {"calibration_file":"wlcal1b_3210322.wls"}, "binning"),
            ):
                wrong_npz = root/(name+".npz")
                np.savez(wrong_npz, **(fields | changes))
                with patch.multiple(minimal_envi, **(opts | {"RESPONSE_NPZ":wrong_npz}),
                                    OUTPUT=root/name):
                    with self.assertRaisesRegex(ValueError,error):
                        minimal_envi.convert()
                    self.assertFalse((root/(name+".dat")).exists())
            # A matching buffer shape alone is not sufficient: verify ROI metadata.
            wrong = self.make_capture(root,"wrongDark",dark,2,2,OffsetX=1)
            with patch.multiple(minimal_envi, **(opts | {"DARK":wrong}), OUTPUT=root/"bad"):
                with self.assertRaisesRegex(ValueError,"camera settings"):
                    minimal_envi.convert()
                self.assertFalse((root/"bad.dat").exists())
            # Raw data do not require any reference or XML.
            (sample/(sample.name+".xml")).unlink()
            with patch.multiple(minimal_envi, **(opts | {"NORMALIZE":False, "RESPONSE_NPZ":root/"missing.npz"}),
                                OUTPUT=root/"raw_no_xml"):
                hdr = minimal_envi.convert()
                expected = np.stack([a.T[:,1:14] for a in sample_frames])
                np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"),"<f4").reshape(expected.shape), expected)
