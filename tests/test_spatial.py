import unittest
import numpy as np
from spatial import directional, envelope, phase, images


class SpatialAudit(unittest.TestCase):
    def test_gradient(self):
        p = dict(df=-300, lam=0.02508, cs=1.2e7)
        x, y, h = 0.41, -0.32, 1e-6

        def chi(u, v):
            return phase(u, v, p, 40, 37)

        dx = (chi(x + h, y) - chi(x - h, y)) / (2 * h)
        dy = (chi(x, y + h) - chi(x, y - h)) / (2 * h)
        expected = np.exp(-((0.0003 / (2 * p["lam"])) ** 2) * (dx**2 + dy**2))
        self.assertAlmostEqual(expected, envelope(x, y, p, 40, 37, 0.3), places=8)

    def test_rotation_and_convergence(self):
        rows = directional()
        for row in rows:
            np.testing.assert_allclose(row["patched"], row["32"], atol=0.001, rtol=0)
            if row["A1"] == 0:
                self.assertEqual(row["measured"], row["patched"])
            if row["A1"] == 50 and row["A1a"] == 0:
                other = next(
                    r
                    for r in rows
                    if r["A1"] == 50 and r["alpha"] == row["alpha"] and r["A1a"] == 90
                )
                np.testing.assert_allclose(row["32"], other["32"][::-1], atol=1e-12)
                self.assertGreater(abs(np.diff(row["32"])[0]), 0.04)
                self.assertLess(abs(np.diff(row["measured"])[0]), 1e-10)

    def test_native_image(self):
        for row in images("au"):
            self.assertLess(row["replay_max_error"], 1e-5)
            if not row["A1"]:
                self.assertEqual(row["change"]["normalized_rms"], 0)
