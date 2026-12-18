from dataclasses import replace
import unittest

import numpy as np

from pocket_sample.demo import detect, distance_change, example_frames, experiment
from pocket_sample.inference import PocketOnly


class PocketOnlyTests(unittest.TestCase):
    def setUp(self):
        self.frames = example_frames()
        self.inputs = [(f, detect(f)) for f in self.frames]

    def test_detector_maps_only_the_nine_selected_residues(self):
        for frame, p in self.inputs:
            self.assertEqual(p.residue_ids, frame.residue_ids[:9])
            self.assertEqual(p.score_rows, (0, 1, 3, 4, 5, 6, 7, 8, 9))
            np.testing.assert_array_equal(frame.select(p), frame.xyz[:9])

    def test_rigid_motion_and_opening(self):
        ref, rigid, opened = experiment(self.frames)
        self.assertEqual(ref.vector.shape, (36,))
        np.testing.assert_allclose(ref.vector, rigid.vector, atol=1e-12)
        # In condensed distance order, pair (0, 8) has index 7.
        self.assertAlmostEqual(ref.vector[7], 4.0)
        self.assertAlmostEqual(opened.vector[7], 8.0)
        self.assertAlmostEqual(distance_change(ref, opened), 1.176, places=3)

    def test_batch_keeps_frames_and_pocket_ids(self):
        # Exercise the encoder interface independently of pair distances.
        model = PocketOnly(lambda batch: [x.mean(axis=0) for x in batch])
        results = model.forward_p_only(self.inputs)
        for result, (frame, pocket) in zip(results, self.inputs):
            self.assertEqual(result.pocket, pocket)
            np.testing.assert_allclose(result.vector, frame.xyz[:9].mean(axis=0))
        self.assertEqual(len(results), len(self.inputs))
        self.assertEqual(model.forward_p_only([]), [])

    def test_misaligned_input(self):
        frame, p = self.inputs[0]
        with self.assertRaisesRegex(ValueError, "different frames"):
            self.frames[1].select(p)
        with self.assertRaisesRegex(ValueError, "missing"):
            frame.select(replace(p, residue_ids=("30B",)))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            PocketOnly(lambda batch: None).forward_p_only(self.inputs * 2)

    def test_encoder_contract(self):
        for output in (np.ones((2, 4)), np.ones(3), np.ones((3, 0)), np.full((3, 4), np.nan)):
            with self.subTest(shape=output.shape), self.assertRaises(ValueError):
                PocketOnly(lambda batch: output).forward_p_only(self.inputs)

    def test_comparison_needs_matching_residues(self):
        ref, _, other = experiment(self.frames)
        changed = replace(other.pocket, residue_ids=other.pocket.residue_ids[::-1])
        with self.assertRaisesRegex(ValueError, "matching residues"):
            distance_change(ref, replace(other, pocket=changed))
        with self.assertRaisesRegex(ValueError, "residue pair"):
            distance_change(ref, replace(other, vector=np.ones(1)))
