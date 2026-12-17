"""HAADF probe sampling. Lengths in nm, angles in mrad."""

import json
import os
import tempfile
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.constants import h, e, m_e, c
from scipy.fft import fftfreq, ifft2
from instrument import microscope

energy = 200_000 * e
LAM = 1e9 * h / np.sqrt(2 * m_e * energy * (1 + energy / (2 * m_e * c * c)))
CS = 5000
DF = 80


def probe(fov, angle, factor):
    # Same periodic box and reciprocal edge taper. Integrate fine pixels
    # symmetrically around each scan point, including the periodic boundary.
    step = fov / 224
    if factor < 1 or factor % 2 != 1 or angle / 1000 / LAM >= factor / (2 * step):
        raise ValueError("Use odd oversampling sufficient for the full aperture")
    n = 256 * factor
    k = fftfreq(n, step / factor)
    q2 = k[:, None] ** 2 + k**2
    amplitude = np.clip((angle / 1000 / LAM - np.sqrt(q2)) * 256 * step + 0.5, 0, 1)
    phase = np.pi * LAM * q2 * (DF + 0.5 * CS * LAM**2 * q2)
    intensity = abs(ifft2(amplitude * np.exp(-1j * phase))) ** 2
    coarse = (
        np.roll(intensity, (factor // 2,) * 2, axis=(0, 1))
        .reshape(256, factor, 256, factor)
        .sum((1, 3))
    )
    return coarse / coarse.sum()


def radius(grid, fov):
    if (
        grid.shape != (256, 256)
        or not np.isfinite(grid).all()
        or grid.min() < 0
        or not np.isclose(grid.sum(), 1)
    ):
        raise ValueError("Invalid probe intensity")
    k = fftfreq(256) * 256
    r = np.hypot(k[:, None], k).ravel() * fov / 224
    order = r.argsort()
    return float(r[order[np.searchsorted(grid.ravel()[order].cumsum(), 0.5)]])


def acquire(fov, angle, grid=None):
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "probe"
        env = {}
        if grid is not None:
            path.write_text(json.dumps(grid.ravel().tolist(), allow_nan=False))
            env = dict(
                PROBE_FILE=str(path),
                NODE_OPTIONS="--import="
                + Path(__file__).with_name("pupil_control.mjs").resolve().as_uri(),
            )
        with patch.dict(os.environ, env), microscope() as t:
            settings = dict(
                mode="stem",
                specimen="au",
                kV=200,
                detector="haadf",
                convergence_mrad=angle,
                fov_nm=fov,
                defocus_nm=DF,
            )
            t.set(**settings)
            state = t.state()
            expected = dict(**settings, detector_mrad=[60, 200], Cs_um=5)
            if (
                any(state[key] != value for key, value in expected.items())
                or any(state["aberrations"].values())
                or t.profile()["magCal"] != 1
            ):
                raise ValueError("Unexpected microscope settings")
            image = t.acquire().image.astype(float)
            if (
                image.shape != (224, 224)
                or not np.isfinite(image).all()
                or not image.std()
            ):
                raise ValueError("Invalid STEM frame")
        native = (
            None
            if grid is None
            else np.fromfile(str(path) + ".native", np.float64).reshape(256, 256)
        )
        return image, native


def audit():
    rows = []
    for fov in (8, 30):
        original = []
        corrected = []
        cases = []
        for angle in (16, 20):
            image, _ = acquire(fov, angle)
            coarse = probe(fov, angle, 5)
            fine = probe(fov, angle, 7)
            a, native = acquire(fov, angle, coarse)
            b, repeat = acquire(fov, angle, fine)
            if not np.array_equal(native, repeat):
                raise ValueError("Inconsistent unmodified probe")
            from frames import capture

            capture(f"pupil-{fov}-{angle}", image, b)
            capture(
                f"probe-{fov}-{angle}", np.fft.fftshift(native), np.fft.fftshift(fine)
            )
            original.append(image)
            corrected.append(b)
            cases.append(
                dict(
                    angle_mrad=angle,
                    native_r50_nm=radius(native, fov),
                    fine_r50_nm=radius(fine, fov),
                    coarse_r50_nm=radius(coarse, fov),
                    rms_5_vs_7=float(np.sqrt(np.mean((a - b) ** 2))),
                    rms_native_vs_7=float(np.sqrt(np.mean((image - b) ** 2))),
                )
            )

        def change(pair):
            delta = pair[1] - pair[0]
            return dict(
                changed_pixels=int(np.count_nonzero(delta)),
                rms=float(np.sqrt(np.mean(delta**2))),
                relative_to_contrast=float(np.sqrt(np.mean(delta**2)) / pair[0].std()),
            )

        rows.append(
            dict(
                fov_nm=fov,
                axis_limit_mrad=1000 * LAM * 112 / fov,
                corner_limit_mrad=1000 * LAM * 112 * np.sqrt(2) / fov,
                cases=cases,
                native=change(original),
                oversampled=change(corrected),
            )
        )
    return rows
