# Les Fortiches · Challenge 3.9 · TEM-view physics audit

Open [index.html](index.html) offline to compare all six checks. After setup, run `python run.py viewer preview` to regenerate the viewer and its JSON data in a new directory, then open `preview/index.html`.

At 200 kV, increasing the probe convergence semi-angle from 16 to 20 mrad leaves the simulated gold image unchanged over a 30 nm field of view. Over an 8 nm field, the same change alters the image. We trace this difference to the grid used to calculate the probe.

## Reproduce the result

Use Python 3.12 in a virtual environment, Node.js 22.24 and Git. Run these commands from the extracted project directory. Setup needs internet access to fetch the pinned simulator and starter kit into `.dependencies`. Setup applies the patch supplied by the kit.

```sh
python -m pip install -r requirements.txt
python run.py setup
python run.py test
python run.py audit results --only pupil
```

In `results/pupil.json`, compare `native_r50_nm` and `fine_r50_nm`, the radii enclosing half the probe intensity on the original and refined grids. We held defocus at +80 nm and the high-angle annular dark-field (HAADF) detector at 60–200 mrad.

| Field of view | Semi-angle | TEM-view radius | Refined radius |
|---|---:|---:|---:|
| 8 nm | 16 mrad | 0.893 nm | 0.893 nm |
| 8 nm | 20 mrad | 1.145 nm | 1.145 nm |
| 30 nm | 16 mrad | 0.552 nm | 0.898 nm |
| 30 nm | 20 mrad | 0.552 nm | 1.144 nm |

For electron wavelength λ and scan step Δx, the [sampling limit](https://er-c.org/index.php/software/stem-stm-simulation/dr-probe/dr-probe-documentation/dr-probe-documentation-gui/dr-probe-documentation-gui-sample/) along each grid axis is approximately λ/(2Δx). At 30 nm across 224 pixels, even the grid corner reaches only 13.24 mrad. Both apertures therefore include every sampled frequency. We recomputed the probe on a finer grid and integrated its intensity over each scan pixel. Refining by factors of five and seven gave the same radii.

## Run all six checks

Use a new output directory for each run. Run `python run.py audit all-results` for the full audit, or replace `pupil` in the example with one of the following names.

| Check | Observation and control |
|---|---|
| `tilt` | All five tested stage tilts left gold diffraction unchanged. Silicon diffraction and gold transmission images responded. A single-scattering calculation for one gold particle predicts a tilt response but omits the support and multiple scattering. |
| `coherence` | Compared with averaging image intensities over defocus, the temporal envelope reduced mean intensity by 0.87% for gold, 0.91% for silicon and 2.71% for SrTiO₃. A second calculation propagates the same exit wave at each defocus. |
| `spatial` | With 50 nm of twofold astigmatism at 90° and a 0.3 mrad source radius, the spatial envelope was 0.572 along both axes at 0.5 Å⁻¹. Numerical integration over a Gaussian source gave 0.768 and 0.381. |
| `haadf` | Independent acquisitions recovered the implemented atomic-number exponent of 1.7 across eight elements. Reloading a different atomic structure in one session could reuse the previous image. Clearing the cached maps on specimen replacement restored agreement with independent sessions. |
| `calibration` | Changing the magnification factor from 1.00001 to 1.00008 in one session left the image unchanged. Independent sessions resolved the difference. Reversing the order and increasing the step test the dependence on acquisition history. |

These are numerical checks of [TEM-view](https://github.com/Advanced-EM/TEM-view/tree/54f8bba11a448ea0872020695580ede2923d27b8) under the specified conditions. The reference calculations isolate individual effects. They do not establish accuracy on experimental data.

TEM-view and the [challenge kit](https://github.com/Advanced-EM/TEM-view-hackathon-2026/tree/8cc3755640e0c2b881a4c56113390a2a989ed2cc/challenges/04-physics-audit) © 2026 Roberto dos Reis. The [hackathon license](https://github.com/Advanced-EM/TEM-view-hackathon-2026/blob/8cc3755640e0c2b881a4c56113390a2a989ed2cc/LICENSE.md) governs their use. This package excludes both repositories.
