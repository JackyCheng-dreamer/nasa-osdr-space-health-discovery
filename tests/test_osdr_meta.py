from __future__ import annotations
import math
import unittest
from osdr_discovery.meta_analysis import StudyEffect, benjamini_hochberg_fdr, dersimonian_laird_meta


class TestOSDRMeta(unittest.TestCase):
    def test_single_study_exact(self) -> None:
        r = dersimonian_laird_meta([StudyEffect("OSD-1", 1.0, 0.25)])
        self.assertEqual(r["pooled_effect"], 1.0)
        self.assertEqual(r["se"], 0.5)
        self.assertEqual(r["z_score"], 2.0)
        self.assertAlmostEqual(r["p_value"], math.erfc(2.0 / math.sqrt(2.0)), places=8)

    def test_homogeneous_zero_tau2(self) -> None:
        effs = [StudyEffect("A", 0.5, 0.1), StudyEffect("B", 0.5, 0.1), StudyEffect("C", 0.5, 0.1)]
        r = dersimonian_laird_meta(effs)
        self.assertEqual(r["tau2"], 0.0)
        self.assertEqual(r["i2_pct"], 0.0)
        self.assertAlmostEqual(r["pooled_effect"], 0.5, places=6)

    def test_heterogeneous_positive_tau2_and_i2(self) -> None:
        effs = [StudyEffect("A", -1.2, 0.05), StudyEffect("B", 0.0, 0.05), StudyEffect("C", 1.4, 0.05)]
        r = dersimonian_laird_meta(effs)
        self.assertGreater(r["tau2"], 0.5)
        self.assertGreater(r["i2_pct"], 80.0)

    def test_invalid_inputs_raise(self) -> None:
        with self.assertRaises(ValueError):
            dersimonian_laird_meta([])
        with self.assertRaises(ValueError):
            dersimonian_laird_meta([StudyEffect("bad", 1.0, 0.0)])

    def test_bh_fdr_monotone_and_order_preserved(self) -> None:
        qs = benjamini_hochberg_fdr([0.04, 0.001, 0.20, 0.01])
        self.assertEqual(len(qs), 4)
        self.assertAlmostEqual(qs[1], 0.004, places=6)
        self.assertAlmostEqual(qs[3], 0.02, places=6)
        self.assertLessEqual(qs[1], qs[3])
        self.assertLessEqual(qs[3], qs[0])
        self.assertLessEqual(qs[0], qs[2])

    def test_bh_fdr_empty(self) -> None:
        self.assertEqual(benjamini_hochberg_fdr([]), [])

    def test_bh_fdr_invalid_raises(self) -> None:
        with self.assertRaises(ValueError):
            benjamini_hochberg_fdr([-0.1, 0.5])
        with self.assertRaises(ValueError):
            benjamini_hochberg_fdr([1.2])

    def test_osdr_client_importable(self) -> None:
        from osdr_discovery import osdr_client
        self.assertTrue(osdr_client.OSDR_SEARCH_URL.startswith("https://osdr.nasa.gov"))


if __name__ == "__main__":
    unittest.main()
