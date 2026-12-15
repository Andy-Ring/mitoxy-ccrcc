"""Check reporting conventions independently of the scientific results."""
import unittest
from mitoxy.figures import _enrichment_q_label


class EnrichmentLabels(unittest.TestCase):
    def test_small_empirical_fdr(self):
        for v in [0.0, 0.0006, 0.000999]:
            self.assertEqual(_enrichment_q_label(v), "q < 0.001")

    def test_display_boundary(self):
        self.assertEqual(_enrichment_q_label(0.001), "q = 0.0010")
        self.assertEqual(_enrichment_q_label(0.01876), "q = 0.0188")

    def test_invalid_fdr(self):
        for v in [-0.1, float("nan"), float("inf"), 1.01]:
            with self.assertRaises(ValueError):
                _enrichment_q_label(v)
