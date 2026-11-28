# 03 · NV-centre sensing: simulation and magnetometer dashboard

[![CI](https://github.com/Madmaxcoder2612/nv-sensing-dashboard/actions/workflows/ci.yml/badge.svg)](https://github.com/Madmaxcoder2612/nv-sensing-dashboard/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/downloads/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Status](https://img.shields.io/badge/status-simulation%20%2B%20early%20hardware-orange)](#limitations)

A learning and physics-study project on quantum magnetic sensing. It simulates how nitrogen-vacancy (NV) centres in diamond sense a 3-axis magnetic field, studies where that measurement is hard (symmetry ambiguity, Earth-field strength, noise), and will compare the simulated sensor with a real MEMS magnetometer on an ESP32-S3 in a live dashboard. It is relevant to quantum sensing and the electronics around it.

> **Disclaimer:** there is no real NV-centre hardware here. Everything about the NV sensor is a simulation. Linewidth (1 MHz), contrast (3 %), bias field and noise levels are **illustrative assumptions**, not measurements. The physical constants are standard textbook values that have **not yet been cross-checked** against a published tool in this repo.

## Goal

Build a project and simulation that is useful to us, check the characteristics of the NV sensor, and study how it is currently simulated and used. (Research notes: published simulation tools exist, and applications include backup navigation, industrial sensing and early biomedical work. See [Background](#background).)

## Contents

- [Results at a glance](#results-at-a-glance)
- [Quick start](#quick-start)
- [How it works](#how-it-works)
- [The physics in short](#the-physics-in-short)
- [Status](#status)
- [Repository layout](#repository-layout)
- [Limitations](#limitations)
- [Next steps](#next-steps)

```mermaid
flowchart LR
    P[physics.py<br/>spin-1 Hamiltonian] --> S[ODMR spectrum<br/>8 dips]
    S --> N[+ simulated noise]
    N --> F[fit.py<br/>recover 3-axis field]
    B[known bias field] --> F
    F --> D[dashboard<br/>next: compare with real MEMS data]
```

## Results at a glance

All numbers are simulated. Field to recover: a small 3-axis signal of about 62 µT on top of a 5 mT bias, 1 MHz linewidth, 3 % total contrast, 20 noise seeds per row.

| Per-point SNR (contrast / noise) | Median field error | 90th percentile |
|---|---|---|
| 60 | 0.74 µT | 1.22 µT |
| 30 | 1.45 µT | 2.41 µT |
| 15 | 2.77 µT | 4.57 µT |
| 6 | 8.43 µT | 70.5 µT |
| 3 | 33.5 µT | 80.9 µT |

At low SNR the fit sometimes locks onto the wrong solution, which is why the 90th percentile jumps. Three findings from the study:

1. **Sign and symmetry ambiguity.** The spectrum of a field **B** is identical to that of each of its 48 signed-permutation images (including **−B**), so the spectrum alone cannot give the field direction. A known bias field resolves it. This is checked by tests.
2. **Earth-field strength is hard.** At about 54 µT all eight dips fit inside a 2.9 MHz span, so with a 1 MHz linewidth they merge into one feature (bottom panel below).
3. **A naive global fit fails.** Fitting the full spectrum from random starting fields gets stuck on narrow dips. Matching the dip positions first, then refining, fixes it.

![ODMR spectra](results/odmr_spectra.png)

## Quick start

```powershell
git clone https://github.com/Madmaxcoder2612/nv-sensing-dashboard
cd nv-sensing-dashboard
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -e ".[test]"
pytest -q
python -m nvsim.run          # writes figures and summary.json to results/
```

## How it works

| File | What it does |
|---|---|
| `src/nvsim/physics.py` | Spin-1 ground-state Hamiltonian, transition frequencies, four NV orientations, ODMR spectrum |
| `src/nvsim/fit.py` | Field fit, symmetry images, bias-field resolution, global search |
| `src/nvsim/run.py` | Produces the figures and `results/summary.json` |
| `tests/test_nvsim.py` | 14 tests: exact Zeeman limit, energy sum rule, tetrahedral axes, 48-fold symmetry, fit accuracy, ambiguity |
| `firmware/mpu6050_raw/` | ESP32-S3 sketch reading an MPU-6050 (accelerometer and gyro, **no magnetometer**) |

## The physics in short

The NV ground state is a spin-1. Its Hamiltonian (in MHz) is `H = D·Sz² + γ·B·S`, with D ≈ 2870 MHz and γ ≈ 28.02 MHz/mT. Two microwave transitions appear as dips in the fluorescence, and their frequencies move with the field component along the NV axis. Diamond has four NV orientations (the cube diagonals), so a field vector produces 8 dips. Strain, electric fields and the nitrogen hyperfine structure are not modelled.

## Status

| Step | State |
|---|---|
| NV simulation: single NV, four orientations, ODMR spectrum | Done, tested |
| 3-axis fit, symmetry ambiguity, bias-field resolution, noise study | Done, tested |
| MPU-6050 read on ESP32-S3 | Sketch written; not yet run on the board |
| Real 3-axis magnetometer, calibration, live dashboard | Waiting on the sensor |
| Electronics chain (lock-in detection, ADC, noise budget) | Not started |
| Cross-check against published tools | Not started |

## Repository layout

```
03-nv-sensing-dashboard/
├── src/nvsim/         physics, fit, run script
├── tests/             pytest suite (14 tests)
├── results/           generated figures and summary.json
├── firmware/          Arduino sketch for ESP32-S3
├── .github/workflows/ CI
└── pyproject.toml
```

## Limitations

- Simulation, not hardware. Real NV sensing needs a diamond sample, a laser, a microwave source and a photodetector.
- Assumed linewidth, contrast and noise; equal population of the four orientations; no strain, electric field or hyperfine structure; valid below about 90 mT.
- Constants D and γ are textbook values, not yet cross-checked.
- Noise is simple Gaussian noise on the spectrum, not a full photon-shot-noise and electronics model.
- The Arduino sketch is not compiled in CI and has not run on the board yet.

## Next steps

1. Cross-check the Hamiltonian and spectra against published open-source tools (SimOS, NV-ODMR-simulation by Galland et al.) without copying their code.
2. Electronics chain: modulated microwaves with lock-in detection, photodiode noise, ADC resolution, and a sensitivity budget.
3. Real magnetometer on the ESP32-S3 with calibration, tilt compensation from the MPU-6050, and a live dashboard next to the simulated NV sensor.
4. A plausibility check between the two sensors (the functional safety angle).

## Background

Found by web search; the summaries were read, not every paper in full, and licences and maintenance of the tools are unchecked.

- Simulation tools: [SimOS](https://arxiv.org/html/2501.05922v1) (Python framework for optically addressable spins, QuTiP backend), [NV-ODMR-simulation](https://arxiv.org/pdf/2301.04106) (open-source Python, single NV and ensembles), [QDsiM](https://arxiv.org/html/2601.11649v1) (noise-aware digital twin; open-source status not confirmed).
- Vector magnetometry with four orientations and the bias-field requirement: [arXiv:2504.18478](https://arxiv.org/html/2504.18478v3). Earth-field resolution problem: [arXiv:2507.00215](https://arxiv.org/html/2507.00215v1).
- Applications: [NIST](https://www.nist.gov/noac/technology/magnetic-and-electric-fields/nv-center-magnetometry), [Fraunhofer IAF](https://www.iaf.fraunhofer.de/en/customers/quantum-systems/quantum-sensing.html), and a [2025 biosensing review](https://arxiv.org/pdf/2609.04733). Navigation and biomedical uses are mostly at prototype or research stage.

## License

MIT, see [LICENSE](LICENSE).
