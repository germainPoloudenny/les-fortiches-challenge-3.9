"""Directional spatial coherence at fixed temporal envelope and specimen."""

import json
from pathlib import Path
import subprocess
import numpy as np
from coherence import compare, exit_wave
from instrument import microscope

CASES = [
    (a, angle, alpha)
    for alpha in (0.08, 0.3)
    for a, angle in ((0, 0), (15, 0), (50, 0), (50, 45), (50, 90))
]


def phase(x, y, p, a, angle):
    q = x * x + y * y
    axis = np.arctan2(y, x) - np.deg2rad(angle)
    return (
        np.pi
        * p["lam"]
        * q
        * (p["df"] + 10 * a * np.cos(2 * axis) + 0.5 * p["cs"] * p["lam"] ** 2 * q)
    )


def envelope(x, y, p, a, angle, alpha):
    # Gradient of chi divided by 2 pi lambda. Distances in Angstrom.
    c, s = np.cos(2 * np.deg2rad(angle)), np.sin(2 * np.deg2rad(angle))
    radial = p["df"] + p["cs"] * p["lam"] ** 2 * (x * x + y * y)
    gx = radial * x + 10 * a * (c * x + s * y)
    gy = radial * y + 10 * a * (s * x - c * y)
    return np.exp(-((np.pi * alpha * 1e-3) ** 2) * (gx * gx + gy * gy))


def integrate(x, y, p, a, angle, alpha, order):
    """Exact phase difference for one sideband relative to the direct beam.
    Gaussian source with 1/e angular radius alpha, matching the native radial limit.
    """
    nodes, w = np.polynomial.hermite.hermgauss(order)
    tilt = nodes * alpha * 1e-3 / p["lam"]
    u, v = tilt[:, None], tilt[None, :]
    delta = phase(x + u, y + v, p, a, angle) - phase(u, v, p, a, angle)
    return float(abs(w @ np.exp(1j * delta) @ w) / np.pi)


def directional():
    js = Path(__file__).with_name("sideband.mjs")
    rows = json.loads(subprocess.check_output(["node", str(js), json.dumps(CASES)]))
    control = js.with_name("a1_control.mjs")
    patched = json.loads(
        subprocess.check_output(
            ["node", "--import", control.as_uri(), str(js), json.dumps(CASES)]
        )
    )
    for row, fixed, case in zip(rows, patched, CASES, strict=True):
        if (row["A1"], row["A1a"], row["alpha"]) != case:
            raise ValueError("Unexpected aberration settings")
        xy = [(row["k"], 0.0), (0.0, row["k"])]
        row["gradient"] = [float(envelope(x, y, row, *case)) for x, y in xy]
        row["patched"] = fixed["measured"]
        np.testing.assert_allclose(row["patched"], row["gradient"], atol=1e-10, rtol=0)
        if case[0] == 0 and row["patched"] != row["measured"]:
            raise ValueError("Isotropic control changed")
        for order in (16, 32):
            row[str(order)] = [integrate(x, y, row, *case, order) for x, y in xy]
        if np.max(np.abs(np.subtract(row["16"], row["32"]))) > 1e-8:
            raise ValueError("Angular quadrature did not converge")
    return rows


def images(specimen):
    p, wave = exit_wave(specimen)
    f = np.fft.fftfreq(p["n"], p["dx"])
    x, y = f[None, :], f[:, None]
    spectrum = np.fft.fft2(wave) * np.exp(
        -0.5 * (np.pi * p["lam"] * p["sigma"] * (x * x + y * y)) ** 2
    )
    rows = []
    with microscope() as t:
        t.set(
            mode="tem",
            specimen=specimen,
            kV=200,
            corrector=False,
            fov_nm=8,
            defocus_nm=-30,
        )
        for a, angle, alpha in CASES:
            t.set_profile(dict(t.profile(), corrector=False, convTEM=alpha))
            t.aberrations(A1=(a, angle))
            ab = t.state()["aberrations"]
            if (ab["A1"], ab["A1a"], t.profile()["convTEM"]) != (a, angle, alpha):
                raise ValueError("Unexpected instrument settings")
            measured = t.acquire().image.astype(float)
            base = spectrum * np.exp(-1j * phase(x, y, p, a, angle))

            def render(magnitude):
                h = envelope(x, y, p, magnitude, angle, alpha)
                return abs(np.fft.ifft2(base * h)[16:-16, 16:-16]) ** 2

            replay = render(0)
            error = float(np.max(abs(measured - replay)))
            if not np.isfinite(error) or error > 1e-5:
                raise ValueError(f"Native replay mismatch: {error}")
            if (a, angle, alpha) == (50, 90, 0.3):
                from frames import capture

                capture("spatial-" + specimen, replay, render(a))
            rows.append(
                dict(
                    A1=a,
                    A1a=angle,
                    alpha=alpha,
                    replay_max_error=error,
                    change=compare(replay, render(a)),
                )
            )
    return rows


def run():
    return dict(
        sidebands=directional(), images={s: images(s) for s in ("au", "si", "sto")}
    )
