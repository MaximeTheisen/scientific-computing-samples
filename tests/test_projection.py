"""Check both scores against distances calculated by hand."""

import math
import unittest

from ensemble.demo import projection_example


class ProjectionTests(unittest.TestCase):
    def test_discarded_axis_changes_the_conclusion(self):
        result = projection_example()
        within = 6.0
        between = (2.0 + math.sqrt(40.0)) / 2
        self.assertAlmostEqual(result["silhouette_ld"], 1.0)
        self.assertAlmostEqual(result["silhouette_hd"], (between - within) / within)
