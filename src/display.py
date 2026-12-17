"""Pack simulated pairs with one shared intensity scale and a separate residual scale."""

from pathlib import Path
import base64
import json
import numpy as np

HERE = Path(__file__).parent
MATERIALS = {"au": "Gold", "si": "Silicon", "sto": "SrTiO₃"}


def encode(pair, log=False):
    a, b = pair.astype(float)
    if a.shape not in ((224, 224), (256, 256)) or not np.isfinite(pair).all():
        raise ValueError("Invalid image dimensions or intensity")
    if log and min(a.min(), b.min()) < 0:
        raise ValueError("Negative diffraction intensity")
    delta = abs(a - b)
    shown = np.log1p(pair.astype(float)) if log else pair.astype(float)
    low, high = shown.min(), shown.max()
    if high <= low:
        raise ValueError("Empty display range")

    def pack(x):
        return base64.b64encode(
            np.rint(np.clip(x, 0, 1) * 255).astype("uint8")
        ).decode()

    return dict(
        n=len(a),
        a=pack((shown[0] - low) / (high - low)),
        b=pack((shown[1] - low) / (high - low)),
        diff=pack(delta / (delta.max() or 1)),
        peak=float(delta.max()),
        rms=float(np.mean(delta**2) ** 0.5),
        changed=int(np.count_nonzero(delta)),
        scale="log(1 + I)" if log else "linear",
        low=float(low),
        high=float(high),
    )


def render(samples, folder):
    def read(name):
        return json.loads((folder / (name + ".json")).read_text())

    labels = json.loads((HERE / "labels.json").read_text(encoding="utf-8"))
    views = {k: [] for k in labels}

    def add(key, file, setting, metric, values):
        entry = encode(
            np.load(samples / (file + ".npy"), allow_pickle=False), key == "tilt"
        )
        views[key].append(dict(setting=setting, metric=metric, values=values, **entry))

    for row in reversed(read("pupil")):
        f = row["fov_nm"]
        for case in reversed(row["cases"]):
            a = case["angle_mrad"]
            vals = [case[k + "_r50_nm"] for k in ("native", "fine")]
            for prefix, kind in [("probe", "Probe"), ("pupil", "Gold image")]:
                add(
                    "pupil",
                    f"{prefix}-{f}-{a}",
                    f"{kind} · {f} nm · {a} mrad",
                    "Probe half-intensity radius (nm)",
                    vals,
                )
    add(
        "tilt",
        "tilt",
        "Gold · +3°",
        "Pixels changed from 0°",
        [
            next(
                x["changed"] for x in read("tilt")["changes"]["au_diff"] if x["x"] == 3
            ),
            read("projection")["changed"],
        ],
    )
    spatial = read("spatial")
    for s, material in MATERIALS.items():
        comp = read(s + "-fourier")["crop"]
        add(
            "coherence",
            "coherence-" + s,
            material,
            "Mean intensity",
            [comp["mean"], comp["reference_mean"]],
        )
        change = next(
            x["change"]
            for x in spatial["images"][s]
            if (x["A1"], x["A1a"], x["alpha"]) == (50, 90, 0.3)
        )
        add(
            "spatial",
            "spatial-" + s,
            material,
            "Contrast (σ / mean)",
            [change["contrast"], change["reference_contrast"]],
        )
    h = read("haadf")["stem"]["forward"]
    add(
        "haadf",
        "haadf",
        "C → Au · HAADF",
        "Pixels changed from carbon",
        [h[k][-2] for k in ("native_changed", "fresh_changed")],
    )
    cal = read("calibration")[0]
    add(
        "calibration",
        "calibration",
        "Gold · TEM",
        "Max. change from first image",
        [cal["same_session_max"], cal["fresh_max"]],
    )
    if set(views) != set(labels) or not all(views.values()):
        raise ValueError("Missing comparison")
    payload = json.dumps(
        dict(labels=labels, views=views), allow_nan=False, separators=(",", ":")
    ).replace("<", r"\u003c")
    template = (HERE / "viewer.html").read_text(encoding="utf-8")
    if template.count("@@DATA@@") != 1:
        raise ValueError("Missing viewer payload slot")
    (folder / "index.html").write_text(
        template.replace("@@DATA@@", payload), encoding="utf-8", newline="\n"
    )
