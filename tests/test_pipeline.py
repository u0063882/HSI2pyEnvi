import tempfile
import shutil
import unittest
from unittest.mock import patch
from pathlib import Path

import numpy as np
from PIL import Image
from hsi2pyenvi import run, quantize, smooth_spectral, resolve_range, match_references, prepare_response, run_sensor, load_response, read_calibration, sensor_calibration, split_regions, SENSOR_PROFILES, run_transmittance, labview_convert_transmittance, calibration_for_capture, response_location, mark_response_failure, measurement_output_dir


class PipelineTests(unittest.TestCase):
    def test_measurement_destination(self):
        with tempfile.TemporaryDirectory() as tmp:
            session = Path(tmp)
            for camera in ("FX10", "FX17"):
                (session / camera / "TA0").mkdir(parents=True)
            for source in ("FX10", "FX17"):
                folder = session / source / "TA0"
                for sensor in ("FX10", "FX17"):
                    expected = session / f"{sensor}ENVI"
                    self.assertEqual(measurement_output_dir(folder, sensor), expected)
                    with patch("hsi2pyenvi.run_sensor",
                                                          return_value=[expected / "TA0.hdr"]) as convert:
                        ok, result = labview_convert_transmittance(str(folder), sensor)
                        self.assertTrue(ok, result)
                        self.assertEqual(convert.call_args.args, (sensor, session / sensor, expected))
                self.assertEqual(measurement_output_dir(folder, "FX10", session / "custom"),
                                 session / "custom")

    def test_missing_redirect_does_not_use_other_camera(self):
        with tempfile.TemporaryDirectory() as tmp:
            session = Path(tmp)
            folder = session / "FX10" / "TA0"
            folder.mkdir(parents=True)
            ok, report = labview_convert_transmittance(str(folder), "FX17")
            self.assertFalse(ok)
            self.assertIn(str(session / "FX17" / "TA0"), report)

    def test_full_pipeline(self):
        from unittest.mock import patch
        # Most synthetic acquisitions are only eight columns wide.
        for sensor in ("FX10", "FX17"):
            patcher = patch.dict(SENSOR_PROFILES[sensor], {"split_points": []})
            patcher.start()
            self.addCleanup(patcher.stop)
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
                          BinningHorizontal=1, BinningVertical=2, Gain=1)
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
            paths = run(root, out, calibration, white_refs=("WhiteRef_light",), datatype="int16",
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
                run(root, out, calibration, white_refs=("WhiteRef_light",), datatype="int16",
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
                                        white_refs=("WhiteRef_light",), dark_refs=("DarkRef_light",))
            self.assertTrue(external.is_file())
            self.assertEqual(Path(load_response("FX10", external)[3]),
                             captures / "WhiteRef_light")
            # Independently prepare an FX17 response with half the bare-light DN.
            fx17_folder = ref_root / "FX17"
            shutil.copytree(ref_folder, fx17_folder, ignore=shutil.ignore_patterns("response.npz"))
            for xml in fx17_folder.rglob("*.xml"):
                xml.write_text(xml.read_text().replace("FX10", "FX17").replace("BinningVertical</Name><Val>2", "BinningVertical</Name><Val>1"))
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
            self.assertIn("data type = 4", paths2[0].read_text())
            np.testing.assert_array_equal(np.fromfile(out2 / "sample.dat", dtype="<f4"),
                                          (raw / 1e7).astype("<f4"))
            with self.assertRaises(ValueError):
                load_response("FX17", fixed)
            with self.assertRaises(ValueError):
                run_sensor("FX17", root, out2, reference_root=ref_root, calibration_root=cal_root)
            root17 = Path(tmp) / "FX17"
            shutil.copytree(root, root17)
            for xml in root17.rglob("*.xml"):
                xml.write_text(xml.read_text().replace("FX10", "FX17").replace("BinningVertical</Name><Val>2", "BinningVertical</Name><Val>1"))
            out17 = Path(tmp) / "fx17_envi"
            run_sensor("FX17", root17, out17, reference_root=ref_root, calibration_root=cal_root, datatype="int16",
                       x_range=(2,6), y_range=(2,-1), wavelength_range=(550,950),
                       apply_savgol=False)
            np.testing.assert_array_equal(np.fromfile(out17 / "sample.dat", dtype="<i2"), 5000)
            # Use spatially distinct values so reassembly tests verify order,
            # not merely the output shape or constant intensities.
            for j in range(5):
                frame = d + (np.arange(8)[None,:] + j) % 10
                Image.fromarray(frame.astype(np.uint16)).save(root / "sample" / f"frame{j}.tif")
            opts = dict(reference_root=ref_root, calibration_root=cal_root, datatype="int16",
                        x_range=(2,6), y_range=(2,-1), wavelength_range=(550,950),
                        apply_savgol=False)
            full = run_sensor("FX10", root, Path(tmp)/"unsplit", split_points=[], **opts)
            expected = np.fromfile(full[0].with_suffix(".dat"), dtype="<i2").reshape(3,5,10)
            split = run_sensor("FX10", root, Path(tmp)/"splitx",
                               split_points=[2,4], split_axis="X", **opts)
            self.assertEqual([p.name for p in split], ["sample_1.hdr","sample_2.hdr","sample_3.hdr"])
            parts = [np.fromfile(p.with_suffix(".dat"),dtype="<i2").reshape(3,w,10)
                     for p,w in zip(split,[2,2,1])]
            np.testing.assert_array_equal(np.concatenate(parts,axis=1),expected)
            self.assertIn("Xrange: [4 5]", split[1].read_text())
            self.assertIn("samples = 1", split[2].read_text())
            split = run_sensor("FX10", root, Path(tmp)/"splity",
                               split_points=[1], split_axis="Y", **opts)
            parts = [np.fromfile(p.with_suffix(".dat"),dtype="<i2").reshape(h,5,10)
                     for p,h in zip(split,[1,2])]
            np.testing.assert_array_equal(np.concatenate(parts,axis=0),expected)
            self.assertIn("Yrange: [3 4]", split[1].read_text())
            self.assertIn("lines = 2", split[1].read_text())
            # Explicit acquisitions must not be skipped because of their names.
            repeat_paths = run_transmittance(root / "repeat_ignored",
                                           output_dir=Path(tmp)/"explicit_repeat", **opts)
            self.assertEqual([p.name for p in repeat_paths], ["repeat_ignored.hdr"])
            # A completed acquisition is supplied as a folder, not a batch root.
            paths_latest = run_transmittance(root / "sample", output_dir=Path(tmp)/"latest", **opts)
            self.assertEqual([p.name for p in paths_latest], ["sample.hdr"])
            np.testing.assert_array_equal(
                np.fromfile(paths_latest[0].with_suffix(".dat"), dtype="<i2").reshape(3,5,10),
                expected)
            with patch("hsi2pyenvi.run_sensor", return_value=paths_latest) as convert:
                ok, result = labview_convert_transmittance(str(root/"sample"))
                self.assertTrue(ok)
                self.assertEqual(result, str(paths_latest[0]))
                self.assertEqual(convert.call_args.args, ("FX10", root, root.parent/"FX10ENVI"))
                self.assertEqual(convert.call_args.kwargs["measurements"], ["sample"])
                self.assertEqual(convert.call_args.kwargs["split_points"], [])
            ok, result = labview_convert_transmittance(str(root/"not_present"))
            self.assertFalse(ok)
            self.assertIn("FileNotFoundError", result)
            # Sensor presets are in original (not cropped) X coordinates.
            full_spatial = run_sensor("FX10", root, Path(tmp)/"fullspatial",
                                      **{k:v for k,v in opts.items() if k not in ("x_range","y_range")})
            full_header = full_spatial[0].read_text()
            self.assertIn("samples = 8", full_header)
            self.assertIn("lines = 5", full_header)
            with patch.dict(SENSOR_PROFILES["FX10"], {"split_points": [3,5]}):
                preset = run_sensor("FX10", root, Path(tmp)/"preset",
                                    **opts)
                parts = [np.fromfile(p.with_suffix(".dat"),dtype="<i2").reshape(3,w,10)
                         for p,w in zip(preset,[2,2,1])]
                np.testing.assert_array_equal(np.concatenate(parts,axis=1), expected)
                self.assertIn("Xrange: [2 3]",preset[0].read_text())
                self.assertIn("Xrange: [6 6]",preset[2].read_text())
            with patch.dict(SENSOR_PROFILES["FX10"], {"split_points": [3]}):
                two = run_sensor("FX10", root, Path(tmp)/"preset_two", **opts)
                self.assertEqual(len(two), 2)
                self.assertIn("Xrange: [2 3]", two[0].read_text())
                self.assertIn("Xrange: [4 6]", two[1].read_text())
            with patch.dict(SENSOR_PROFILES["FX10"], {"split_points": None}):
                one = run_sensor("FX10", root, Path(tmp)/"preset_none", **opts)
                self.assertEqual([p.name for p in one], ["sample.hdr"])
                np.testing.assert_array_equal(
                    np.fromfile(one[0].with_suffix(".dat"), dtype="<i2").reshape(3,5,10),
                    expected)

            # Missing white response, missing sample dark, and both missing:
            # raw DN is exported exactly (no gain scaling, smoothing or clipping).
            raw_expected = np.stack([(d + (np.arange(8)[None,:]+j)%10).T[1:6,1:11]
                                     for j in range(1,4)])
            missing_ref_root = Path(tmp)/"no_response"
            messages = []
            missing = run_sensor("FX10", root, Path(tmp)/"missingwhite",
                                 **(opts | {"reference_root": missing_ref_root}),
                                 messages=messages)
            self.assertIn("WARNING:", messages[0])
            self.assertIn("Bare-light reference unavailable", messages[0])
            self.assertIn("data type = 4", missing[0].read_text())
            self.assertIn("normalization_status: raw_dn", missing[0].read_text())
            self.assertIn("reflectance scale factor = 1", missing[0].read_text())
            np.testing.assert_array_equal(
                np.fromfile(missing[0].with_suffix(".dat"), dtype="<f4").reshape(3,5,10), raw_expected)
            marker = ref_folder/"response.failed.txt"
            marker.write_text("missing white capture")
            msgs = []
            stale = run_sensor("FX10", root, Path(tmp)/"stale", **opts, messages=msgs)
            self.assertIn("preparation failed", msgs[0])
            marker.unlink()
            dark = root/"DarkRef_sample"
            temporary_dark = Path(tmp)/"saved_dark"
            shutil.move(dark, temporary_dark)
            try:
                for label, rr in (("missingdark",ref_root),("missingboth",missing_ref_root)):
                    msgs = []
                    pieces = run_sensor("FX10", root, Path(tmp)/label,
                                        **(opts | {"reference_root":rr}),
                                        split_points=[2], messages=msgs)
                    self.assertIn("No compatible sample dark reference",msgs[0])
                    if label == "missingboth":
                        self.assertIn("Bare-light reference unavailable", msgs[0])
                    parts = [np.fromfile(p.with_suffix(".dat"),dtype="<f4").reshape(3,w,10)
                             for p,w in zip(pieces,[2,3])]
                    np.testing.assert_array_equal(np.concatenate(parts,axis=1),raw_expected)
                with patch("hsi2pyenvi.run_sensor", wraps=lambda *args, **kw: run_sensor(
                        *args, **(kw | opts))) as mocked:
                    ok, message = labview_convert_transmittance(str(root/"sample"),
                                                             output_dir=str(Path(tmp)/"lvraw"))
                    self.assertTrue(ok)
                    self.assertIn("WARNING:",message)
                    self.assertIn("sample.hdr",message)
            finally:
                shutil.move(temporary_dark,dark)
            calibration.write_text("".join(f"{w+1} 5\n" for w in wavelengths))
            with self.assertRaisesRegex(ValueError, "grid differs"):
                run_sensor("FX10", root, out2, reference_root=ref_root,
                           calibration_root=cal_root)

    def test_offline_batch_runner(self):
        from unittest.mock import patch
        from run_batch import convert_folder
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("TA0", "Test1", "repeat1", "DarkRef_a", "WHITEREF_b", "ENVI", "notes"):
                folder = root / name
                folder.mkdir()
                if name != "notes":
                    (folder / "frame.PNG").touch()
            def mock_convert(folder, sensor, output, *, overwrite, messages):
                self.assertEqual(sensor, "FX10")
                self.assertEqual(output, root / "ENVI")
                if folder.name == "TA0":
                    raise ValueError("synthetic failure")
                if folder.name == "Test1":
                    messages.append("WARNING: fallback")
                return [output / (folder.name + ".hdr")]
            with patch("run_batch.run_transmittance", side_effect=mock_convert) as convert:
                result = convert_folder("FX10", root)
                self.assertEqual([call.args[0].name for call in convert.call_args_list],
                                 ["repeat1", "TA0", "Test1"])
                self.assertEqual(result["processed"], 2)
                self.assertEqual(result["failed"], 1)
                self.assertEqual(result["warnings"], 1)
                self.assertEqual(len(result["outputs"]), 2)

    def test_split_validation(self):
        for points in ([0], [5], [2,2], [3,1], [1,2,3], [1.5], [[1]], True, [True]):
            with self.subTest(points=points), self.assertRaises(ValueError):
                split_regions(points, "X", 5, 3)
        self.assertEqual(split_regions(None, "X", 5, 3), [(slice(0,5),slice(0,3))])
        self.assertEqual(split_regions(np.array([],dtype=np.int32), "Y", 5, 3),
                         [(slice(0,5),slice(0,3))])

    def test_fixed_wavelength_ranges(self):
        for sensor, limits in (("FX10", (525, 970)), ("FX17", (1000, 1150))):
            self.assertEqual(SENSOR_PROFILES[sensor]["wavelength_range"], limits)
            self.assertEqual(SENSOR_PROFILES[sensor]["x_range"], (1,float("inf")))
            self.assertEqual(SENSOR_PROFILES[sensor]["y_range"], (1,float("inf")))
            self.assertEqual(SENSOR_PROFILES[sensor]["split_points"],
                             [350,750] if sensor == "FX10" else [200,420])
            wl, _ = read_calibration(sensor_calibration(sensor))
            keep = wl[(wl >= limits[0]) & (wl <= limits[1])]
            self.assertGreater(len(keep), 11)

    def test_all_native_binning_modes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            refs = tmp / "references"
            for sensor, native in (("FX10",448), ("FX17",224)):
                root = tmp / sensor
                root.mkdir()
                by_binning = {}
                for b in (1,2,4,8):
                    n = native // b
                    def capture(name, exposure, image, frames=3):
                        folder = root / name
                        folder.mkdir()
                        fields = dict(Model_Name=sensor, Width=8, Height=n, OffsetX=0,
                                      OffsetY=0, BinningHorizontal=1, BinningVertical=b,
                                      ExposureTime=exposure, Gain=1)
                        xml = "<Cluster><Name>CameraParameters</Name>" + "".join(
                            f"<String><Name>{k}</Name><Val>{v}</Val></String>"
                            for k,v in fields.items()) + "</Cluster>"
                        (folder / (name+".xml")).write_text(xml)
                        for i in range(frames):
                            Image.fromarray(image.astype(np.uint16)).save(folder/f"frame{i}.tif")
                        return folder
                    d = np.full((n,8),100)
                    w = d.copy()
                    w[:,2:5] += 2000
                    capture(f"DarkRef_b{b}_sample",2,d)
                    capture(f"DarkRef_b{b}_white",1,d)
                    white = capture(f"WhiteRef_b{b}",1,w)
                    sample = capture(f"sample_b{b}",2,d+1)
                    path, (wl, fwhm) = calibration_for_capture(sensor, sample)
                    self.assertEqual(len(wl),n)
                    count = np.count_nonzero((wl>=SENSOR_PROFILES[sensor]["wavelength_range"][0]) &
                                             (wl<=SENSOR_PROFILES[sensor]["wavelength_range"][1]))
                    response = prepare_response(sensor,reference_root=refs,captures_root=root,
                                                white_refs=[white.name])
                    self.assertEqual(response, response_location(sensor, refs/sensor, path))
                    by_binning[b] = (sample, count, path, response)
                # Mixed spectral modes in one batch use independent WLS and NPZ files.
                output = tmp / f"output_{sensor}"
                paths = run_sensor(sensor,root,output,reference_root=refs,split_points=[], datatype="int16")
                self.assertEqual(len(paths),4)
                for b,(sample,count,path,response) in by_binning.items():
                    h = output/(sample.name+".hdr")
                    self.assertIn(f"bands = {count}",h.read_text())
                    self.assertIn(str(path), h.read_text())
                    self.assertIn(f"native_spectral_bands: {native//b}",h.read_text())
                    np.testing.assert_array_equal(np.fromfile(h.with_suffix(".dat"),dtype="<i2"),2500)
                # A missing/failed response at one grid cannot affect another grid.
                sample, count, path, response = by_binning[8]
                mark_response_failure(sensor, refs/sensor, "test marker", path)
                fallback = run_transmittance(sample,sensor,tmp/f"fallback_{sensor}",
                                           reference_root=refs,split_points=[], datatype="int16")
                self.assertIn("normalization_status: raw_dn",fallback[0].read_text())
                np.testing.assert_array_equal(np.fromfile(fallback[0].with_suffix(".dat"),dtype="<f4"),101)
                other = by_binning[1][0]
                valid = run_transmittance(other,sensor,tmp/f"valid_{sensor}",
                                        reference_root=refs,split_points=[], datatype="int16")
                self.assertIn("normalization_status: transmittance",valid[0].read_text())
                xml = sample/(sample.name+".xml")
                xml.write_text(xml.read_text().replace("BinningVertical</Name><Val>8",
                                                      "BinningVertical</Name><Val>4"))
                with self.assertRaisesRegex(ValueError,"Check spectral binning"):
                    calibration_for_capture(sensor,sample)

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
