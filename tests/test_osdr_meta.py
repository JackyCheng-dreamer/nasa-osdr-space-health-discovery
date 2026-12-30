from __future__ import annotations
import math
import unittest
from osdr_discovery.meta_analysis import StudyEffect, benjamini_hochberg_fdr, dersimonian_laird_meta
from osdr_discovery.osdr_client import fetch_study_metadata


class TestOSDRMeta(unittest.TestCase):
    def test_single_study_exact(self) -> None:
        r = dersimonian_laird_meta([StudyEffect("OSD-1", 1.0, 0.25)])
        self.assertAlmostEqual(r["pooled_effect"], 1.0, places=9)
        self.assertAlmostEqual(r["se"], 0.5, places=9)
        self.assertAlmostEqual(r["z_score"], 2.0, places=9)
        self.assertAlmostEqual(r["p_value"], math.erfc(2.0 / math.sqrt(2.0)), places=12)

    def test_tiny_variance_no_overflow(self) -> None:
        effs = [StudyEffect("A", 1.0, 1e-200), StudyEffect("B", 1.0, 2e-200)]
        r = dersimonian_laird_meta(effs)
        self.assertTrue(math.isfinite(r["pooled_effect"]))
        self.assertTrue(math.isfinite(r["tau2"]))

    def test_homogeneous_zero_tau2(self) -> None:
        effs = [StudyEffect("A", 0.5, 0.1), StudyEffect("B", 0.5, 0.1), StudyEffect("C", 0.5, 0.1)]
        r = dersimonian_laird_meta(effs)
        self.assertEqual(r["tau2"], 0.0)
        self.assertAlmostEqual(r["pooled_effect"], 0.5, places=9)

    def test_heterogeneous_positive_tau2_and_i2(self) -> None:
        effs = [StudyEffect("A", -1.2, 0.05), StudyEffect("B", 0.0, 0.05), StudyEffect("C", 1.4, 0.05)]
        r = dersimonian_laird_meta(effs)
        self.assertGreater(r["tau2"], 0.5)
        self.assertGreater(r["i2_pct"], 80.0)

    def test_invalid_inputs_and_bool_rejected(self) -> None:
        for bad in ([], [StudyEffect("bad", 1.0, 0.0)], [StudyEffect("b", True, 0.1)], [StudyEffect("c", 1.0, True)]):
            with self.assertRaises(ValueError):
                dersimonian_laird_meta(bad)  # type: ignore[arg-type]

    def test_bh_fdr_preserves_tiny_genomic_q_values(self) -> None:
        qs = benjamini_hochberg_fdr([1e-12, 0.04, 0.001, 0.20])
        self.assertAlmostEqual(qs[0], 4e-12, places=16)
        self.assertGreater(qs[0], 0.0)
        self.assertLessEqual(qs[0], qs[2])
        self.assertLessEqual(qs[2], qs[1])
        self.assertLessEqual(qs[1], qs[3])

    def test_bh_fdr_invalid_and_bool_rejected(self) -> None:
        for bad in ([-0.1], [1.2], [float("nan")], [True]):
            with self.assertRaises(ValueError):
                benjamini_hochberg_fdr(bad)  # type: ignore[arg-type]

    def test_fetch_study_metadata_rejects_bad_id(self) -> None:
        with self.assertRaises(ValueError):
            fetch_study_metadata("OSD-../../etc/passwd")


if __name__ == "__main__":
    unittest.main()
