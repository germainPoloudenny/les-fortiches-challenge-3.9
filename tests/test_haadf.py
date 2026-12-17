import unittest
import numpy as np
from haadf import ELEMENTS, exponent


class ScalingTest(unittest.TestCase):
    def test_recovers_independent_power_with_background(self):
        images = np.full((len(ELEMENTS), 224, 224), 0.3)
        images[:, 112, 147] += np.array(list(ELEMENTS.values())) ** 1.94
        self.assertAlmostEqual(exponent(images)["exponent"], 1.94, places=6)

    def test_stale_frame_rejected(self):
        with self.assertRaisesRegex(ValueError, "No increasing"):
            exponent(np.ones((len(ELEMENTS), 224, 224)))
