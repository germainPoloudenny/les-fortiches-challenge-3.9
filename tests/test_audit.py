import unittest
import numpy as np
from coherence import average, sigma_nm, fourier_control
from tilt import particle, rocking, acquire
from audit import projection_control


class Audit(unittest.TestCase):
    def test_allowed_reflection(self):
        xyz, g = particle()
        self.assertAlmostEqual(np.linalg.norm(g), np.sqrt(8) / 4.078)
        np.testing.assert_allclose(np.exp(2j * np.pi * (g @ xyz)), 1, atol=1e-12)

    def test_rocking(self):
        for radius in (18, 21, 24):
            self.assertLess(
                rocking(3, 0.025079, radius), rocking(0, 0.025079, radius) / 5
            )

    def test_gaussian(self):
        offsets = np.array([-1.0, 0.0, 1.0])
        np.testing.assert_allclose(
            average(np.array([[1.0, 2.0], [2.0, 2.0], [3.0, 2.0]]), offsets, 1),
            [2.0, 2.0],
        )
        with self.assertRaises(ValueError):
            average(np.ones((3, 2)), offsets, 0)
        self.assertAlmostEqual(
            sigma_nm(dict(Cc=1.2, dE=0.7, dVV=1e-6, dII=0.5e-6)), 2.86476, places=5
        )

    def test_projection(self):
        self.assertGreater(projection_control()["changed"], 0)
        self.assertTrue(np.array_equal(acquire("au", 3, 0)[0], acquire("au", 0, 0)[0]))

    def test_propagation(self):
        result = fourier_control("sto")
        self.assertLess(result["quadrature_max_error"], 1e-7)
        grid = result["full_grid"]
        self.assertAlmostEqual(grid["reference_mean"], grid["coherent_mean"], places=10)
        self.assertLess(grid["native_mean"], grid["reference_mean"])
