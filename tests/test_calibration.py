import unittest
from calibration import audit


class CalibrationTest(unittest.TestCase):
    def test_order_and_larger_step(self):
        forward, reverse, control = audit()
        for row in (forward, reverse):
            self.assertEqual(row["same_session_max"], 0)
            self.assertGreater(row["history_dependent_pixels"], 0)
        self.assertEqual(control["history_dependent_pixels"], 0)
        self.assertGreater(control["same_session_max"], 0)
