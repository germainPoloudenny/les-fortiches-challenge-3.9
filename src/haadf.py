"""HAADF scaling and specimen replacement checks on the pinned headless kit."""

from pathlib import Path
import os
from unittest.mock import patch
import numpy as np
from instrument import microscope

ELEMENTS = {"C": 6, "O": 8, "Si": 14, "Ti": 22, "Cu": 29, "Sr": 38, "Ag": 47, "Au": 79}


def frame(t, element, mode="stem", x=8):
    # A two-atom gold reference fixes the frame normalization. The third atom
    # changes species, while the centroid and support stay fixed.
    xyz = f"3\nReference\nAu -4 0 -2\nAu -4 0 2\n{element} {x} 0 0"
    loaded = t.load_xyz(xyz, name=f"{element}-{x}.xyz")
    t.set(
        mode=mode,
        kV=200,
        fov_nm=5,
        thickness_nm=1,
        detector="haadf",
        convergence_mrad=22,
        defocus_nm=0,
        camera_length_mm=1000,
    )
    state = t.state()
    if (
        loaded["atoms"] != 3
        or element not in loaded["elements"]
        or state["specimen"] != "xyz"
        or state["mode"] != mode
    ):
        raise ValueError("Unexpected specimen or mode")
    if mode == "stem" and (
        state["detector_mrad"] != [66, 200] or state["thickness_nm"] != 1
    ):
        raise ValueError("Unexpected detector or support")
    image = t.acquire().image.astype(float)
    if not np.isfinite(image).all() or image.std() == 0:
        raise ValueError("Invalid image")
    return image


def series(mode, keys, guard=False):
    options = {}
    if guard:
        options["NODE_OPTIONS"] = (
            "--import="
            + Path(__file__).with_name("specimen_control.mjs").resolve().as_uri()
        )
    with patch.dict(os.environ, options), microscope() as t:
        return np.stack([frame(t, e, mode, x) for e, x in keys])


def exponent(images):
    from scipy.optimize import least_squares

    z = np.array(list(ELEMENTS.values()), float)
    y, x = np.indices(images.shape[1:]) - 111.5
    roi = np.hypot(x - 8 * 224 / 50, y) <= 10
    signal = images[:, roi].sum(axis=1)
    if signal[-1] <= signal[0]:
        raise ValueError("No increasing C to Au signal")
    levels = (signal - signal[0]) / (signal[-1] - signal[0])

    def residual(n):
        return (z**n - z[0] ** n) / (z[-1] ** n - z[0] ** n) - levels

    fit = least_squares(residual, [1.5], bounds=(0.1, 4))
    if not fit.success or fit.active_mask.any():
        raise ValueError("Unresolved atomic-number dependence")
    return dict(
        exponent=float(fit.x[0]),
        elements=list(ELEMENTS),
        integrals=signal.tolist(),
        max_error_at_1_7=float(abs(residual(1.7)).max()),
    )


def audit():
    keys = [(element, 8) for element in ELEMENTS]
    result = {}
    for mode in ("stem", "tem", "diff"):
        sequence = keys if mode == "stem" else [keys[0], keys[-1]]
        sequence = sequence + [("Au", 11)]
        fresh = np.stack([series(mode, [key])[0] for key in sequence])
        if mode == "stem":
            result["scaling"] = exponent(fresh[:-1])
        runs = {}
        for name, ids in (
            ("forward", list(range(len(sequence)))),
            ("reverse", [len(sequence) - 2, 0]),
            ("move", [-2, -1]),
        ):
            order = [sequence[i] for i in ids]
            native = series(mode, order)
            corrected = series(mode, order, True)
            reference = fresh[ids]
            if not np.array_equal(corrected, reference) or not np.array_equal(
                native[0], reference[0]
            ):
                raise ValueError(f"{mode}: replay mismatch")
            if mode == "stem" and name == "forward":
                from frames import capture

                capture("haadf", native[-2], reference[-2])
            runs[name] = dict(
                order=order,
                native_changed=[int(np.count_nonzero(a - native[0])) for a in native],
                fresh_changed=[
                    int(np.count_nonzero(a - reference[0])) for a in reference
                ],
                max_error=float(abs(native - reference).max()),
                corrected_max_error=float(abs(corrected - reference).max()),
            )
        result[mode] = runs
    return result
