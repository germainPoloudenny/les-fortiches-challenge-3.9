from instrument import microscope
import numpy as np


def acquire(t, m):
    t.set_profile(dict(t.profile(), magCal=m))
    t.set(
        mode="tem",
        specimen="au",
        kV=200,
        corrector=False,
        fov_nm=20,
        defocus_nm=-90,
        dose=400,
    )
    if t.profile()["magCal"] != m:
        raise ValueError("Unexpected calibration")
    return t.acquire().image.astype(float)


def audit():
    rows = []
    for a, b in [(1.00001, 1.00008), (1.00008, 1.00001), (1.00001, 1.0002)]:
        with microscope() as t:
            x = acquire(t, a)
            y = acquire(t, b)
        with microscope() as t:
            z = acquire(t, b)
        if not np.isfinite([x, y, z]).all() or np.array_equal(x, z):
            raise ValueError("Invalid independent calibration control")
        if not rows:
            from frames import capture

            capture("calibration", y, z)
        rows.append(
            dict(
                start=a,
                end=b,
                same_session_max=float(abs(y - x).max()),
                fresh_max=float(abs(z - x).max()),
                history_dependent_pixels=int(np.count_nonzero(y != z)),
                pixels=int(y.size),
            )
        )
    return rows
