"""Finite FCC gold tilt control for TEM-view's 200 kV SAED."""

import numpy as np


def acquire(specimen, x, y, mode="diff"):
    from instrument import microscope

    with microscope() as tem:
        tem.set(
            specimen=specimen,
            mode=mode,
            kV=200,
            camera_length_mm=1000,
            tilt_x_deg=x,
            tilt_y_deg=y,
        )
        state = tem.state()
        if (
            state["tilt_deg"] != [x, y]
            or state["specimen"] != specimen
            or state["mode"] != mode
            or state["kV"] != 200
        ):
            raise ValueError("Unexpected acquisition geometry")
        image = tem.acquire().image
        if not np.isfinite(image).all() or image.std() == 0:
            raise ValueError("Invalid acquisition")
        return image, state


def particle(radius=21.0, azimuth=0.42):
    # Central particle in makeGold, [110] zone. FCC sites on a half-cell grid.
    a = 4.078
    n = int(np.ceil(2 * radius / a))
    h = np.mgrid[-n : n + 1, -n : n + 1, -n : n + 1].reshape(3, -1)
    xyz = (
        h[:, (h.sum(0) % 2 == 0) & ((h * h).sum(0) * (a / 2) ** 2 <= radius**2)] * a / 2
    )
    u = 2**-0.5
    c, s = np.cos(azimuth), np.sin(azimuth)
    rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]) @ np.array(
        [[u, -u, 0], [0, 0, -1], [u, u, 0]]
    )
    return rot @ xyz, rot @ np.array([2, -2, 0]) / a


def rocking(angle, wavelength, radius=21.0):
    # Kinematic |sum exp(2pi i q.r)|^2/N^2 at the untilted transverse 220
    # position. Tilt toward detector x. No substrate or dynamical scattering.
    xyz, g = particle(radius)
    k = 1 / wavelength
    q = np.array([g[0], g[1], np.sqrt(k * k - g @ g) - k])
    t = np.deg2rad(angle)
    c, s = np.cos(t), np.sin(t)
    rotated = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]) @ xyz
    return float(abs(np.mean(np.exp(2j * np.pi * (q @ rotated)))) ** 2)


def audit():
    changes = {}
    for specimen, mode in [("au", "diff"), ("si", "diff"), ("au", "tem")]:
        ref, state = acquire(specimen, 0, 0, mode)
        if specimen == "au" and mode == "diff":
            lam = state["wavelength_pm"] * 0.01
        rows = []
        for x, y in [(-3, 0), (-1, 0), (1, 0), (3, 0), (0, 3)]:
            tilted, _ = acquire(specimen, x, y, mode)
            rows.append(
                dict(
                    x=x,
                    y=y,
                    changed=int(np.count_nonzero(ref != tilted)),
                    pixels=int(ref.size),
                    max_delta=float(abs(ref - tilted).max()),
                )
            )
        changes[specimen + "_" + mode] = rows
    return dict(
        changes=changes,
        wavelength_A=lam,
        atoms=particle()[0].shape[1],
        rocking={str(angle): rocking(angle, lam) for angle in (-3, -1, 0, 1, 3)},
    )
