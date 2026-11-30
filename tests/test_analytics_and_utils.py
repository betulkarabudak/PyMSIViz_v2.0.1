import unittest
import numpy as np
from core.analytics import benjamini_hochberg, compute_pixel_ratio
from core.utils import bisect_spectrum, crop_zero_rows_cols, validate_numeric_input
from core.roi_mgr import ROIManager


class TestAnalyticsAndUtils(unittest.TestCase):
    def test_benjamini_hochberg_correction(self):
        pvals = [0.01, 0.04, 0.03, 0.005]
        qvals = benjamini_hochberg(pvals)
        self.assertEqual(len(qvals), 4)
        # All q-values must be >= raw p-values and <= 1.0
        for p, q in zip(pvals, qvals):
            self.assertGreaterEqual(q, p)
            self.assertLessEqual(q, 1.0)
        # Empty array test
        self.assertEqual(len(benjamini_hochberg([])), 0)

    def test_bisect_spectrum(self):
        mzs = np.array([100.0, 100.5, 101.0, 102.0, 105.0])
        lo, hi = bisect_spectrum(mzs, 101.0, tol=0.6)
        self.assertEqual(lo, 1)  # 100.5 is within 101.0 ± 0.6 (100.4 to 101.6)
        self.assertEqual(hi, 2)  # 101.0 is within

        # No peak in range returns hi < lo
        lo_none, hi_none = bisect_spectrum(mzs, 200.0, tol=0.5)
        self.assertLess(hi_none, lo_none)

    def test_crop_zero_rows_cols(self):
        img = np.zeros((10, 10), dtype=float)
        img[3:7, 2:5] = 100.0
        cropped, rows, cols = crop_zero_rows_cols(img)
        self.assertEqual(cropped.shape, (4, 3))
        self.assertEqual(rows[0], 3)
        self.assertEqual(rows[-1], 6)
        self.assertEqual(cols[0], 2)
        self.assertEqual(cols[-1], 4)

    def test_validate_numeric_input(self):
        self.assertEqual(validate_numeric_input("123.45", "test"), 123.45)
        self.assertEqual(validate_numeric_input("0", "test", allow_zero=True), 0.0)
        with self.assertRaises(ValueError):
            validate_numeric_input("-5", "test", allow_zero=False)
        with self.assertRaises(ValueError):
            validate_numeric_input("abc", "test")

    def test_roi_manager(self):
        mgr = ROIManager()
        mask = np.ones((5, 5), dtype=bool)
        mgr.add_roi(name="Tumor", mask=mask, z=1)
        self.assertTrue(mgr.has_rois())
        self.assertEqual(mgr.names(), ["Tumor"])
        self.assertIsNotNone(mgr.get_roi("Tumor"))
        mgr.remove_roi("Tumor")
        self.assertFalse(mgr.has_rois())

    def test_compute_pixel_ratio(self):
        # 1. Noise cancellation test:
        # bio1 is 80.0, bio2 is 20.0 (expected ratio = 4.0)
        # Random severe matrix and topography multipliers (0.3 to 3.0)
        np.random.seed(42)
        noise = np.random.uniform(0.3, 3.0, (10, 10)).astype(np.float32)
        im1 = 80.0 * noise
        im2 = 20.0 * noise

        ratio = compute_pixel_ratio(im1, im2)
        # All valid tissue pixels must cancel out noise and equal 4.0
        np.testing.assert_allclose(ratio, 4.0, rtol=1e-4)

        # 2. Background suppression test (zeros remain zero)
        im1[0, 0] = 0.0
        im2[0, 0] = 0.0
        ratio_masked = compute_pixel_ratio(im1, im2)
        self.assertEqual(ratio_masked[0, 0], 0.0)

        # 3. Shape mismatch test
        with self.assertRaises(ValueError):
            compute_pixel_ratio(np.ones((5, 5)), np.ones((5, 6)))



if __name__ == '__main__':
    unittest.main()
