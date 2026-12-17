import base64
import unittest
import json
from pathlib import Path
import numpy as np
from display import encode


class ViewerTests(unittest.TestCase):
    def test_scale_and_residual(self):
        pair = np.zeros((2, 224, 224))
        pair[:, 1, 1] = [1, 2]
        pair[:, 2, 2] = [1, 1]
        row = encode(pair)
        a, b, d = [base64.b64decode(row[k]) for k in ("a", "b", "diff")]
        self.assertEqual((a[225], b[225], d[225]), (128, 255, 255))
        self.assertEqual((a[450], b[450], d[450]), (128, 128, 0))
        self.assertEqual(row["changed"], 1)
        self.assertAlmostEqual(row["rms"], 1 / 224)

    def test_invalid_images(self):
        for x in [
            np.ones((2, 224, 224)),
            np.full((2, 224, 224), np.nan),
            np.zeros((2, 4, 4)),
        ]:
            with self.assertRaises(ValueError):
                encode(x)

    def test_packaged_data(self):
        page = Path(__file__).resolve().parents[1] / "index.html"
        data = json.loads(
            page.read_text(encoding="utf-8")
            .split('id="data">')[1]
            .split("</script>")[0]
        )
        self.assertEqual(set(data["views"]), set(data["labels"]))
        self.assertEqual(
            {k: len(v) for k, v in data["views"].items()},
            dict(pupil=8, spatial=3, coherence=3, calibration=1, tilt=1, haadf=1),
        )
        for cases in data["views"].values():
            for case in cases:
                for key in ("a", "b", "diff"):
                    self.assertEqual(
                        len(base64.b64decode(case[key], validate=True)), case["n"] ** 2
                    )
        p = data["views"]["pupil"]
        self.assertEqual(p[0]["a"], p[2]["a"])
        self.assertNotEqual(p[0]["b"], p[2]["b"])
        self.assertNotEqual(p[4]["a"], p[6]["a"])
