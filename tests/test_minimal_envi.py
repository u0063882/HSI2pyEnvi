import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from PIL import Image
import minimal_envi


class MinimalConverterTests(unittest.TestCase):
    def test_raw_and_transmission(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            a = np.full((12,8),100,dtype=np.uint16)
            def capture(name, data, exposure):
                folder = root/name
                folder.mkdir()
                (folder/(name+".xml")).write_text(
                    f"<Cluster><Name>CameraParameters</Name><U32><Name>ExposureTime</Name>"
                    f"<Val>{exposure}</Val></U32><U32><Name>Gain</Name><Val>1</Val></U32></Cluster>")
                for i in range(3):
                    Image.fromarray(data).save(folder/f"{i}.tiff")
                return folder
            w = a.copy()
            w[:,2:5] += 2000
            cal = root/"cal.wls"
            np.savetxt(cal,np.c_[np.arange(12)+600,np.ones(12)])
            options = dict(SAMPLE=capture("sample",a+1,2), DARK=capture("dark",a,2),
                           BARE_LIGHT=capture("bare",w,1), BARE_DARK=capture("darkbare",a,1),
                           CALIBRATION=cal, BARE_COLUMN=4, WAVELENGTH_RANGE=None, SMOOTH=True)
            with patch.multiple(minimal_envi, **options, NORMALIZE=True, OUTPUT=root/"normalized"):
                hdr = minimal_envi.convert()
                np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"),"<i2"),2500)
                self.assertIn("reflectance scale factor = 10000000.0",hdr.read_text())
            with patch.multiple(minimal_envi, **options, NORMALIZE=False, OUTPUT=root/"raw"):
                hdr = minimal_envi.convert()
                np.testing.assert_array_equal(np.fromfile(hdr.with_suffix(".dat"),"<f4"),101)
                self.assertIn("data type = 4",hdr.read_text())
