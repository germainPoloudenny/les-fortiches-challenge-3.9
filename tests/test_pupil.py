import unittest
import numpy as np
from pupil import probe, radius, acquire, DF


class TestPupil(unittest.TestCase):
    def test_grid_guards(self):
        for factor in (1, 2):
            with self.assertRaises(ValueError):
                probe(30, 20, factor)

    def test_geometric_disk(self):
        # In strong defocus, half the area is inside R/sqrt(2).
        for fov in (8, 30):
            for alpha in (16, 20):
                expected = DF * alpha / 1000 / np.sqrt(2)
                self.assertAlmostEqual(
                    radius(probe(fov, alpha, 5), fov), expected, delta=0.04
                )

    def test_identity_intervention(self):
        image, _ = acquire(30, 16)
        _, native = acquire(30, 16, probe(30, 16, 5))
        replay, _ = acquire(30, 16, native)
        np.testing.assert_array_equal(image, replay)
