"""Check both scores against distances calculated by hand."""

import math
import unittest

import numpy as np

from ensemble.demo import projection_example
from ensemble.evaluation import evaluate_clustering


class ProjectionTests(unittest.TestCase):
    def test_discarded_axis_changes_the_conclusion(self):
        result = projection_example()
        within = 6.0
        between = (2.0 + math.sqrt(40.0)) / 2
        self.assertAlmostEqual(result["silhouette_ld"], 1.0)
        self.assertAlmostEqual(result["silhouette_hd"], (between - within) / within)

    def test_singletons_and_noise_have_undefined_silhouette(self):
        xy = np.arange(4).reshape(-1, 1)
        distances = np.abs(xy - xy.T)
        for labels in ([0, 1, 2, 3], [-1, -1, -1, -1], [0, 0, 0, 0], [-1, 0, 1, 2]):
            with self.subTest(labels=labels):
                result = evaluate_clustering(distances, labels, xy)
                self.assertTrue(math.isnan(result["silhouette_hd"]))
                self.assertTrue(math.isnan(result["silhouette_ld"]))
                self.assertEqual(result["n_noise"], labels.count(-1))

    def test_rejects_misaligned_embedding(self):
        with self.assertRaisesRegex(ValueError, "embedding row"):
            evaluate_clustering(np.zeros((4, 4)), [0, 0, 1, 1], np.zeros((3, 2)))
