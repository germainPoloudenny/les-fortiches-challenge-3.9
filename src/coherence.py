"""Compare the temporal envelope with incoherent defocus averaging at 200 kV."""

import numpy as np


def sigma_nm(profile):
    energy = 200000
    rel = (1 + energy / 510998.95) / (1 + energy / (2 * 510998.95))
    return float(
        profile["Cc"]
        * 1e6
        * rel
        * np.sqrt(
            (profile["dE"] / (2.355 * energy)) ** 2
            + profile["dVV"] ** 2
            + 4 * profile["dII"] ** 2
        )
    )


def average(images, offsets, sigma):
    if sigma <= 0 or len(images) != len(offsets) or not np.isfinite(images).all():
        raise ValueError("Invalid focus series")
    return np.average(images, axis=0, weights=np.exp(-0.5 * (offsets / sigma) ** 2))


def compare(native, reference):
    def contrast(x):
        return x.std() / x.mean()

    return dict(
        mean=float(native.mean()),
        reference_mean=float(reference.mean()),
        mean_deficit_pct=float(100 * (1 - native.mean() / reference.mean())),
        contrast=float(contrast(native)),
        reference_contrast=float(contrast(reference)),
        relative_contrast_error_pct=float(
            100 * (contrast(native) / contrast(reference) - 1)
        ),
        normalized_rms=float(
            np.mean((native / native.mean() - reference / reference.mean()) ** 2) ** 0.5
        ),
    )


def audit(specimen, focus=-30, step=0.2, fov=8):
    from instrument import microscope

    with microscope() as t:
        t.set(
            mode="tem",
            specimen=specimen,
            kV=200,
            corrector=False,
            fov_nm=fov,
            defocus_nm=focus,
        )
        target = dict(t.profile(), corrector=False, convTEM=0.005)
        narrow = dict(target, Cc=0.1, dE=0.05, dVV=0, dII=0)

        def profile(p):
            t.set_profile(p)
            if any(
                t.profile()[key] != p[key]
                for key in ("Cc", "dE", "dVV", "dII", "convTEM", "corrector")
            ):
                raise ValueError("Instrument profile mismatch")

        def frame(z):
            t.set(defocus_nm=float(z))
            state = t.state()
            if (
                state["specimen"] != specimen
                or state["kV"] != 200
                or state["fov_nm"] != fov
                or abs(state["defocus_nm"] - z) > 1e-6
            ):
                raise ValueError("Acquisition settings changed")
            return t.acquire().image.astype(float)

        profile(target)
        native = frame(focus)
        sigma = np.sqrt(sigma_nm(target) ** 2 - sigma_nm(narrow) ** 2)
        profile(narrow)
        extent = 2 * int(np.ceil(5 * sigma / (2 * step)))
        offsets = np.arange(-extent, extent + 1) * step
        images = np.stack([frame(focus + x) for x in offsets])
        ref = average(images, offsets, sigma)
        coarse = average(images[::2], offsets[::2], sigma)
        return dict(
            specimen=specimen,
            focus_nm=focus,
            fov_nm=fov,
            step_nm=step,
            target=target,
            narrow=narrow,
            sigma_nm=sigma_nm(target),
            frames=len(images),
            result=compare(native, ref),
            convergence=compare(coarse, ref),
        )


def exit_wave(specimen):
    import json
    from pathlib import Path
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "wave.bin"
        p = json.loads(
            subprocess.check_output(
                ["node", str(Path(__file__).with_name("wave.mjs")), specimen, str(path)]
            )
        )
        n = p["n"]
        re, im = np.fromfile(path, np.float64).reshape(2, n, n)
    return p, re + 1j * im


def fourier_control(specimen):
    """Propagate the same exit wave and integrate intensities at fixed source aperture."""
    from instrument import microscope

    p, wave = exit_wave(specimen)
    n = p["n"]
    lam, cs, df, sigma = p["lam"], p["cs"], p["df"], p["sigma"]
    f = np.fft.fftfreq(n, p["dx"])
    q = f**2 + f[:, None] ** 2
    beta = np.pi * lam * q
    base = np.fft.fft2(wave) * np.exp(-1j * beta * (df + 0.5 * cs * lam**2 * q))
    base *= np.exp(-((np.pi * p["conv"]) ** 2) * q * (df + cs * lam**2 * q) ** 2)
    envelope = abs(np.fft.ifft2(base * np.exp(-0.5 * (beta * sigma) ** 2))) ** 2
    with microscope() as t:
        t.set(
            mode="tem",
            specimen=specimen,
            kV=200,
            corrector=False,
            fov_nm=8,
            defocus_nm=-30,
        )
        t.set_profile(dict(t.profile(), corrector=False, convTEM=0.005))
        actual = t.acquire().image
    crop = np.s_[16:-16, 16:-16]
    error = float(abs(envelope[crop] - actual).max())
    if error > 1e-5:
        raise ValueError(f"Native replay error: {error}")

    def integrate(step):
        z = np.arange(-6, 6 + step / 2, step)
        weights = np.exp(-z * z / 2)
        out = np.zeros_like(q)
        for offset, w in zip(z, weights / weights.sum()):
            out += (
                w * abs(np.fft.ifft2(base * np.exp(-1j * beta * sigma * offset))) ** 2
            )
        return out

    coarse, ref = integrate(0.125), integrate(0.0625)
    from frames import capture

    capture("coherence-" + specimen, envelope[crop], ref[crop])
    return dict(
        parameters=p,
        replay_max_error=error,
        quadrature_max_error=float(abs(coarse - ref).max()),
        full_grid=dict(
            reference_mean=float(ref.mean()),
            native_mean=float(envelope.mean()),
            coherent_mean=float(np.mean(abs(np.fft.ifft2(base)) ** 2)),
        ),
        crop=compare(envelope[crop], ref[crop]),
    )
