"""Reproduce the physical checks with the pinned hackathon kit."""

import sys
from pathlib import Path
import json
import subprocess
import tempfile


def projection_control():
    import numpy as np
    from tilt import acquire

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "diff.bin"
        subprocess.run(
            ["node", str(Path(__file__).with_name("projection.mjs")), str(path)],
            check=True,
        )
        a, b, c, d = np.fromfile(path, np.float32).reshape(4, 256, 256)
    if not all(np.array_equal(a, x) for x in (b, c, acquire("au", 0, 0)[0])):
        raise ValueError("Unmodified or zero-tilt control mismatch")
    from frames import capture

    capture("tilt", b, d)
    return dict(
        changed=int(np.count_nonzero(c != d)), max_delta=float(abs(c - d).max())
    )


def run(folder, checks):
    import calibration
    import coherence
    import haadf
    import pupil
    import spatial
    import tilt

    methods = {
        "calibration": calibration.audit,
        "haadf": haadf.audit,
        "pupil": pupil.audit,
        "spatial": spatial.run,
        "tilt": tilt.audit,
    }
    folder.mkdir(parents=True)

    def save(name, data):
        (folder / (name + ".json")).write_text(
            json.dumps(data, allow_nan=False, indent=2), encoding="utf-8"
        )

    for check in checks:
        print("Running", check, flush=True)
        if check == "coherence":
            for name in ("au", "si", "sto"):
                save(name + "-fourier", coherence.fourier_control(name))
                save(name, coherence.audit(name))
        else:
            save(check, methods[check]())
            if check == "tilt":
                save("projection", projection_control())


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2:])
