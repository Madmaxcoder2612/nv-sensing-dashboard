# 03 · NV-centre sensing: simulation and magnetometer dashboard

[![CI](https://github.com/Madmaxcoder2612/nv-sensing-dashboard/actions/workflows/ci.yml/badge.svg)](https://github.com/Madmaxcoder2612/nv-sensing-dashboard/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/downloads/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Status](https://img.shields.io/badge/status-simulation%20%2B%20early%20hardware-orange)](#limitations)

A learning and physics-study project on quantum magnetic sensing. It simulates how nitrogen-vacancy (NV) centres in diamond sense a 3-axis magnetic field, studies where that measurement is hard (symmetry ambiguity, Earth-field strength, noise), and will compare the simulated sensor with a real MEMS magnetometer on an ESP32-S3 in a live dashboard. It is relevant to quantum sensing and the electronics around it.

> **Disclaimer:** there is no real NV-centre hardware here. Everything about the NV sensor is a simulation. Linewidth (1 MHz), contrast (3 %), bias field and noise levels are **illustrative assumptions**, not measurements. The physical constants match one published paper (see [Cross-check](#cross-check-against-published-work)) but have not been compared with measured data.

## Goal

Build a project and simulation that is useful to us, check the characteristics of the NV sensor, and study how it is currently simulated and used. (Research notes: published simulation tools exist, and applications include backup navigation, industrial sensing and early biomedical work. See [Background](#background).)

**The dashboard, in the author's own explanation:** it is designed to show the errors in a simulation, in particular how the software catches errors, including false alarms and the quiet periods when results are good. It is a benchmark between two sensors that shows how their errors are generated, how faults are injected, and a mitigation or calibration point of view. The [Two-sensor benchmark and dashboard](#two-sensor-benchmark-and-dashboard) section covers each part of that.

## Contents

- [Results at a glance](#results-at-a-glance)
- [Quick start](#quick-start)
- [How it works](#how-it-works)
- [The physics in short](#the-physics-in-short)
- [Two-sensor benchmark and dashboard](#two-sensor-benchmark-and-dashboard)
- [Fitting the hyperfine triplet](#fitting-the-hyperfine-triplet)
- [Electronics chain (simulated)](#electronics-chain-simulated)
- [Cross-check against published work](#cross-check-against-published-work)
- [Third-party material and notices](#third-party-material-and-notices)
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
| 60 | 0.70 µT | 1.19 µT |
| 30 | 1.38 µT | 2.31 µT |
| 15 | 2.63 µT | 4.54 µT |
| 6 | 9.20 µT | 71.5 µT |
| 3 | 32.5 µT | 81.2 µT |

At low SNR the fit sometimes locks onto the wrong solution, which is why the 90th percentile jumps. Three findings from the study:

1. **Sign and symmetry ambiguity.** The spectrum of a field **B** is identical to that of each of its 48 signed-permutation images (including **−B**), so the spectrum alone cannot give the field direction. A known bias field resolves it. This is checked by tests.
2. **Earth-field strength is hard.** At about 54 µT all eight dips fit inside a 2.9 MHz span, so with a 1 MHz linewidth they merge into one feature (bottom panel below). Adding the real ¹⁴N hyperfine triplet (see [Cross-check](#cross-check-against-published-work)) widens the span to about 7.2 MHz and roughly doubles the width of the merged feature (3.1 to 6.0 MHz at half maximum, 0.3 MHz linewidth).
3. **A naive global fit fails.** Fitting the full spectrum from random starting fields gets stuck on narrow dips. Matching the dip positions first, then refining, fixes it. (My first version of this was only tested on noise-free data and broke under noise, because noise spikes were mistaken for dips. It now smooths the spectrum first, and a regression test covers it.)

Fitting the real hyperfine triplets (details in [Fitting the hyperfine triplet](#fitting-the-hyperfine-triplet)) adds three more findings: the triplet model is more accurate than the single-line model, local fits have a limited capture range, and counting peaks is the wrong way to start a global search.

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
python -m nvsim.dashboard    # writes results/dashboard.html; open it in any browser (works offline)
```

## How it works

| File | What it does |
|---|---|
| `src/nvsim/physics.py` | Spin-1 ground-state Hamiltonian, transition frequencies, four NV orientations, ODMR spectrum |
| `src/nvsim/fit.py` | Field fit, symmetry images, bias-field resolution, global search |
| `src/nvsim/hyperfine.py` | Full 9×9 model with the ¹⁴N nucleus, used only for cross-checking |
| `src/nvsim/chain.py` | Photodiode, amplifier, ADC and lock-in model; noise budget and sensitivity |
| `src/nvsim/benchmark.py` | Two-sensor benchmark: NV and MEMS error models, fault injection, calibration, cross-check monitor, exact false-alarm rate |
| `src/nvsim/dashboard.py` | Builds the self-contained `results/dashboard.html` (own CSS and JavaScript, nothing loaded from the internet) |
| `src/nvsim/run.py` | Produces the figures and `results/summary.json` |
| `tests/test_nvsim.py` | 15 tests: exact Zeeman limit, energy sum rule, polynomial cross-check, tetrahedral axes, 48-fold symmetry, fit accuracy, ambiguity |
| `tests/test_crosscheck.py` | 7 tests against the published paper: constants, Fig. 1b and 1a, hyperfine |
| `tests/test_benchmark.py` | 17 tests: calibration, error budget, monitor statistics, exact false-alarm formula vs simulation, each fault type, blind spots (common cause, no attribution), poor calibration |
| `tests/test_dashboard.py` | 6 tests: no external requests, labelled as simulated, valid embedded data, headline behaviours, the false-alarm illustration really contains a false alarm |
| `tests/test_fit_hyperfine.py` | 7 tests: 24 lines, triplet vs single-line accuracy, documented capture-range failure, global fit under noise, noise regression |
| `tests/test_chain.py` | 13 tests: slope derivation, noise formulas, crossover current, ADC bits, lock-in zero and symmetry, simulation vs formula, documented low-bit failure |
| `firmware/mpu6050_raw/` | ESP32-S3 sketch reading an MPU-6050 (accelerometer and gyro, **no magnetometer**). At start-up it scans the I2C bus and reads the chip's WHO_AM_I register, so it reports wiring faults and which chip the board really carries (some boards sold as MPU-6050 are other chips) |

## The physics in short

The NV ground state is a spin-1. Its Hamiltonian (in MHz) is `H = D·Sz² + γ·B·S`, with D ≈ 2870 MHz and γ ≈ 28.02 MHz/mT. Two microwave transitions appear as dips in the fluorescence, and their frequencies move with the field component along the NV axis. Diamond has four NV orientations (the cube diagonals), so a field vector produces 8 dips. Strain and electric fields are not modelled. The nitrogen hyperfine structure (each line really being a triplet) is only an optional approximation, checked by the cross-check tests.

## Two-sensor benchmark and dashboard

`results/dashboard.html` is one self-contained page (open it in any browser, offline). It has its own CSS and JavaScript and loads nothing from the internet; a test checks that. Everything in it is **simulated**, and it says so on the page.

A fault that is caught (scenario "MEMS offset +3 µT"; the orange band is the fault, and the red bands in chart 2 are alarms):

![Dashboard, a fault being caught](results/dashboard_caught.png)

A false alarm (scenario "No fault, poor calibration"; there is no fault, but the monitor raises an alarm near 102 s). The run drawn was chosen because it contains a false alarm, so it is an illustration, not a typical run; the page says so:

![Dashboard, a false alarm](results/dashboard_false_alarms.png)

To open a particular scenario directly, add it to the file address, for example `dashboard.html?scenario=offset3` (the scenario names are in `src/nvsim/dashboard.py`).

**How it follows the stated goal**

| Point of the goal | Where it is in the dashboard |
|---|---|
| How the sensors' errors are generated | Chart 3, an error budget: MEMS hard-iron offset 11.5 µT, soft-iron distortion 0.9 µT, noise 0.7 µT, slow drift; NV noise 1.7 µT. Chart 1 shows the true field, the NV sensor and the MEMS (raw or calibrated) together |
| Faults injected | 10 fault scenarios: offset, drift, gain error, stuck output, noise burst, spikes, dropout, a fault on the NV sensor, and a fault that hits both sensors the same way |
| How the software catches errors, false alarms, and quiet periods when results are good | Chart 2 shows the monitor statistic against its threshold with the alarm periods marked. The table gives, for each scenario, how often an alarm followed the fault and how fast. The two no-fault scenarios show the quiet case and a false-alarm case. Chart 4 shows the price of catching more faults |
| A benchmark between two sensors | The NV sensor is the reference. The monitor compares it with the MEMS sensor sample by sample |
| A mitigation or calibration point of view | A switch between raw and calibrated MEMS, a visible calibration phase, and a "poor calibration" scenario. Calibration cuts the MEMS RMS error from 11.6 µT to 0.73 µT (the NV sensor's own noise error is 1.73 µT) |

**How it works.** Each run lasts 120 s at 10 Hz. The first 30 s are a calibration phase in which the sensor is rotated through many orientations; the MEMS output is mapped onto the NV output by a least-squares fit (a 3×3 matrix plus an offset). The monitor then forms the difference between the two sensors, normalises it by its fault-free noise level (a chi-square statistic with 3 degrees of freedom for white noise), and raises an alarm when at least 3 of the last 5 samples exceed a threshold set for a 1 % per-sample false-exceed probability. A fault starts at 60 s. The nominal false-alarm rate is computed exactly with a 32-state Markov chain and checked against simulation by a test.

**Results** (300 simulated runs per scenario, so each percentage is uncertain by about ±3 points; alarm after fault means any alarm in the 60 s after the fault starts):

| Scenario | Alarm after fault | Median time to alarm | Reading |
|---|---|---|---|
| No fault, good calibration | 1.3 % | n/a | quiet |
| No fault, poor calibration | 15.7 % | n/a | false alarms |
| MEMS offset +3 µT | 100 % | 0.9 s | caught |
| MEMS offset +1 µT | 12.3 % | n/a | mostly missed |
| NV offset +3 µT | 100 % | 0.6 s | caught, but the monitor cannot say which sensor is wrong |
| MEMS slow drift 0.05 µT/s | 100 % | 42 s | caught late |
| MEMS gain error 5 % | 26.7 % | 33 s | partly caught |
| MEMS stuck at last value | 100 % | 0.9 s | caught |
| MEMS noise ×5 | 100 % | 0.5 s | caught |
| MEMS spikes 10 µT | 50.7 % | 23 s | partly caught |
| MEMS reads zero | 100 % | 0.2 s | caught |
| Same +5 µT offset on both sensors | 1.3 % | n/a | **blind spot** |

**Findings**

1. **Large faults are caught within seconds, small ones are not.** A 1 µT offset is about the size of the residual noise, and a 2 % gain error is essentially invisible (details in the dashboard).
2. **False alarms: nominal against observed.** For ideal white noise the exact rate is 0.21 per hour. In fault-free simulation it was 0.38 per hour. With a weak calibration it was 7.4 per hour, about 20 times worse than with a good one.
3. **That last finding came from testing, not from design.** My first version calibrated on slow sinusoids only. False alarms were 34 times the nominal rate and appeared after the calibration window. I confirmed the cause by calibrating with a rotating field instead, which brought the exceedance rate back to about 1.2 %. The lesson is that a calibration must excite all axes. The weak version is kept as a deliberate scenario.
4. **Two blind spots, by design of a two-sensor cross-check.** A fault shared by both sensors cancels in the difference (a common-cause failure), and a fault in either sensor looks the same, so the monitor cannot attribute it. Both are covered by tests. They need a third sensor, independent self-checks or a safe-state rule.
5. **Persistence trades false alarms for missed intermittent faults.** Requiring 3 of 5 samples filters isolated spikes, so about half of the spike runs are never reported. Borderline faults also make the alarm flicker.

My first drift model was too aggressive and made the baseline look worse than it was; I changed it so that drift is injected as a fault and normal drift is small. I also report the no-fault alarm rate next to every detection rate, because an alarm after a fault is only evidence if the same window is quiet without one.

## Fitting the hyperfine triplet

Real NV dips are triplets (¹⁴N, 2.14 MHz apart), so the field fit was repeated on triplet data (1 MHz lines, noise 0.001 of the baseline, 10 noise seeds per point, bias 5 mT). All simulated.

| Signal on top of the bias | Local fit, triplet model | Local fit, single-line model |
|---|---|---|
| 5 µT | 3.4 µT | 3.6 µT |
| 20 µT | 2.5 µT | 4.9 µT |
| 40 µT | 3.5 µT | 4.7 µT |
| 50 µT | 4.0 µT | 88 µT (wrong component) |
| 60 µT | 88 µT (wrong component) | 89 µT (wrong component) |

Median field error. Findings:

1. **The triplet model is about 1.3 to 2 times more accurate** than the single-line model on triplet data for signals of 10 to 40 µT, and about equal at 5 µT.
2. **A local fit has a capture range.** Started from the bias field, it works up to a signal of about 40 to 50 µT, which is roughly half the triplet spacing (2.14 MHz is about 76 µT). Beyond that it settles on a neighbouring hyperfine component and is off by about 88 µT. A test documents this.
3. **Counting peaks is the wrong way to start a global search with triplets.** Two line centres only about 7 MHz apart merge once each is a smoothed triplet, so only 7 peaks exist and the "8th" is a random noise bump. This produced seed-dependent failures of about 1 mT. The coarse stage now compares whole smoothed spectra instead, then refines with the full triplet model. In a 12-run check it recovered the field every time (median 2.8 µT at both 60 and 200 µT signals, about 5 s per fit). 12 runs is a small sample, not a guarantee.

![Hyperfine fit](results/hyperfine_fit.png)

## Electronics chain (simulated)

`src/nvsim/chain.py` models the path *fluorescence → photodiode → transimpedance amplifier → ADC → lock-in → field*. Every value is an **illustrative assumption**: 1 µA photocurrent, 1 MΩ feedback resistor at 300 K, 16-bit ADC with 2.5 V full scale at 200 kS/s, one resolved dip of 1 % depth and 1 MHz width, 1 kHz microwave frequency modulation. Noise is white and Gaussian; laser, microwave and drift noise are not modelled, so these sensitivities are idealised lower bounds that a real device would not reach.

| Result | Value |
|---|---|
| Noise densities at 1 µA | shot 0.566 pA/√Hz, Johnson 0.129 pA/√Hz, 16-bit ADC 0.035 pA/√Hz |
| Shot-noise-limited sensitivity | 1.10 nT/√Hz (closed form and an independent route agree to 1e-9) |
| With Johnson noise, ideal slope detection | 1.13 nT/√Hz |
| Time-domain lock-in simulation, 16-bit ADC | 1.30 nT/√Hz, about 12 to 19 % worse than ideal because it uses only the first harmonic |
| Crossover current where Johnson equals shot noise | 2kT/(eR) ≈ 52 nA for 1 MΩ; below that the resistor dominates |

Findings:

1. **Photocurrent decides everything here.** At 1 µA the shot noise dominates and the ADC barely matters above about 13 bits (1.39 nT/√Hz at 13 bits against 1.30 at 16 bits in the simulation).
2. **The simple ADC noise formula is only valid while the ADC step is not much larger than the analog noise.** The simulation sits 15 to 23 % above it (mostly the lock-in's first-harmonic loss) from 18 down to 11 bits, and the two disagree badly below that: at 8 bits it predicts 17 nT/√Hz but the simulation gives about 7. A test documents this limit on purpose. The simulated curve at very low bit depths is also erratic, because quantisation error is then not random.
3. **Lock-in depth matters.** The best FM depth found by a scan was 0.35 of the linewidth.

![Noise budget and ADC resolution](results/chain_noise.png)

## Cross-check against published work

Reference: Y. Zhu, E. Losero, C. Galland and V. Goblot, "Simulation of ODMR Spectra from Nitrogen-Vacancy Ensembles in Diamond for Electric Field Sensing", [arXiv:2301.04106](https://arxiv.org/abs/2301.04106) (2023), licensed [CC BY 4.0](http://creativecommons.org/licenses/by/4.0/) (the licence link on its arXiv page). Only its equations, constants and figure readings were used, with this credit; no text or figures were reproduced.

**Independence note.** The authors' code repository is GPL-3.0. **No code was copied** and the models here are written from the paper's equations. For transparency: a helper tool that read web pages for me also read that script (read-only, as a summary), so I removed the one test that depended on it (the axis convention) and sourced the g-factor independently, as above.

| Check | Result |
|---|---|
| D at room temperature: paper 2.870 GHz | Same (2870 MHz) |
| Gyromagnetic ratio: paper 2.80 MHz/G | Same, 2.803 MHz/G, from the NV g-factor 2.0028 ± 0.0003 (Loubser and van Wyk, 1978, as quoted in NV reviews; I read the reviews' summaries, not the 1978 paper). I first used the free-electron g (2.0023), which is 0.024 % lower; that is about 1 µT at 5 mT, similar in size to the fit errors, so I switched |
| Fig. 1b: a 1.8 G axial field splits the line centres by 2γB∥ | Model gives 10.09 MHz, and centres at 2864.96 and 2875.04 MHz, matching the plotted peaks (about 2865 and 2875) to the precision readable from the figure (~0.2 MHz) |
| Fig. 1a: ¹⁴N gives three lines 2.14 MHz apart at zero field | Reproduced by a full 9×9 model built from the paper's Eq. 2 to 4 (`hyperfine.py`) |
| On-axis lines of the 9×9 model vs the 3×3 model plus a triplet | Agree within 0.05 MHz for 0.18, 1 and 3 mT |
| 3×3 eigenvalues vs a hand-derived characteristic polynomial | Agree to 1e-6 MHz for 25 random fields |

**Not compared:** transition strengths (ODMR amplitudes), electric-field and strain terms, and sensitivity figures. The SimOS text I read does not state NV constants, so there was nothing numerical to compare. The main noise table above uses single lines; triplets are covered in the hyperfine fitting section.

## Provenance and independence

All code, tests, figures and text in this repository were written by the author of this repo, from physics equations and published numbers. Nothing was copied or ported from another project. Where each number comes from:

| Item | Source |
|---|---|
| Zero-field splitting D = 2870 MHz | Zhu et al. 2023 (CC BY 4.0), stated in the text |
| Electron g-factor 2.0028 | Loubser and van Wyk, 1978, as quoted in NV reviews (summaries read, not the original) |
| Bohr magneton / h = 13.99625 MHz/mT | [NIST CODATA 2022](https://physics.nist.gov/cuu/Constants/Table/allascii.txt): 1.399 624 491 71 × 10¹⁰ Hz/T (checked 2026-11-28; the code value is rounded, relative difference below 1e-7) |
| ¹⁴N hyperfine A∥ = 2.14 MHz, A⊥ = 2.7 MHz, quadrupole P = 4.95 MHz, nuclear γ = 0.31 kHz/G | Zhu et al. 2023, Eq. 4 and the text below it |
| Spin-1 matrices, Hamiltonian form | Standard quantum mechanics; paper Eq. 2 to 4 for the NV terms |
| Four NV axes | Crystallography: the four ⟨111⟩ directions of diamond |
| 3×3 characteristic polynomial, 48-fold symmetry argument | Derived by hand for this project and tested |
| Steepest-slope and shot-noise sensitivity formulas | Derived by hand for this project; a test confirms they equal the textbook closed form (4/(3√3))·FWHM/(γ·C·√R) |
| Shot noise √(2eI), Johnson noise √(4kT/R), ADC step noise LSB/√12 | Standard physics and electronics; e and k are the exact SI values |
| Photocurrent, resistor, ADC bits and rate, dip depth and width, modulation frequency | The author's own illustrative assumptions |
| Benchmark: sensor noise, hard- and soft-iron values, drift, fault sizes, alarm rule (3 of 5, 1 %) | The author's own illustrative assumptions; the NV noise level is informed by the fit study in this repo |
| Chi-square monitor and the exact false-alarm rate (32-state Markov chain) | Standard statistics, derived for this project and tested against simulation |
| Dashboard page (HTML, CSS, JavaScript) | Written for this project. The chart colours are the published Okabe-Ito colour-blind-safe palette (colour values only) |
| Linewidth 1 MHz, contrast 3 %, noise levels, bias field | The author's own illustrative assumptions |
| MPU-6050 register addresses (0x6B, 0x3B) and scale factors | Manufacturer's register map (facts); the sketch itself is original |

Dependencies are used as installed packages, not copied: NumPy and SciPy (BSD-3-Clause) and Matplotlib (its own permissive licence). The Arduino/ESP32 board package used to compile the sketch is not included in the repo.

What this does not prove: I cannot show the absence of overlap by comparing with the authors' GPL code, because I deliberately did not open it. The evidence is: all 4 commits are by one account, an identifier search of this repo for the names reported from that script found no matches, and every constant above traces to the paper's text or to independent literature. I am not a lawyer, so "reasonably sure" is the honest level, not "guaranteed".

## Third-party material and notices

Checked on 2026-11-28 from the installed package metadata. Nothing below is copied into or redistributed with this repository; the packages are installed by `pip`.

| Package (version checked) | Licence as declared in its metadata |
|---|---|
| NumPy 2.5.5 | BSD-3-Clause (plus 0BSD, MIT, Zlib, CC0-1.0 for bundled parts) |
| SciPy 1.18.1 | BSD |
| Matplotlib 3.11.2 | Matplotlib licence (based on the Python Software Foundation licence) |
| pytest 9.2.0 | MIT |

Matplotlib's own dependencies (for example Pillow, fonttools, kiwisolver, contourpy, cycler, pyparsing, python-dateutil, packaging) were also checked and are permissive (MIT, BSD, MIT-CMU, Apache-2.0 or BSD-2-Clause). The figures in `results/` are generated by this repository's code; their text uses Matplotlib's bundled DejaVu Sans font, whose licence file ships with Matplotlib.

- **Images:** the only images are the plots generated by `src/nvsim/run.py` and two screenshots of this project's own dashboard page, taken at double resolution with a locally installed browser. The screenshots show text in the viewer's system font; no font file is included in the repository, and the page itself specifies only generic system fonts. No photographs, logos or third-party artwork.
- **Names:** product and organisation names (Arduino, ESP32, MPU-6050, NIST, Fraunhofer and others) belong to their owners and are used only to identify hardware or sources. No affiliation or endorsement is implied.
- **Firmware:** the sketch includes the `Wire.h` header from the Arduino core for the ESP32. This repository does not contain or distribute that core or any compiled firmware. If you ever distribute compiled binaries, check the licence of the board package first (I believe it is LGPL, but I have not verified it).
- **Data:** the repo collects no data, has no analytics, and makes no third-party requests. The dashboard page uses no libraries, fonts or images and contains no web addresses (a test checks this).
- **Not for real use:** this is a learning project. Nothing here is validated for safety-critical or medical use.

## Status

| Step | State |
|---|---|
| NV simulation: single NV, four orientations, ODMR spectrum | Done, tested |
| 3-axis fit, symmetry ambiguity, bias-field resolution, noise study | Done, tested |
| MPU-6050 read on ESP32-S3 | Sketch compiles (see Limitations); not yet run on the board |
| Real 3-axis magnetometer, calibration, live dashboard | Waiting on the sensor |
| Electronics chain (noise budget, ADC, lock-in simulation) | Done in simulation; not compared with a real device |
| Fit with the hyperfine triplet model, capture range, global search | Done in simulation (small samples) |
| Two-sensor benchmark, fault injection, monitor, calibration, dashboard | Done in simulation; no real data yet |
| Cross-check against published work | Done for constants, lines and hyperfine; not for amplitudes, electric field or sensitivity |

## Repository layout

```
03-nv-sensing-dashboard/
├── src/nvsim/         physics, fit, run script
├── tests/             pytest suite (65 tests)
├── results/           generated figures and summary.json
├── firmware/          Arduino sketch for ESP32-S3
├── .github/workflows/ CI
└── pyproject.toml
```

## Limitations

- Simulation, not hardware. Real NV sensing needs a diamond sample, a laser, a microwave source and a photodetector.
- Assumed linewidth, contrast and noise; equal population of the four orientations; no strain or electric field; hyperfine as the nuclear-spin-conserving triplet approximation (checked against the 9×9 model); valid below about 90 mT.
- D and γ match one published paper (see Cross-check); they have not been compared with measured data.
- The benchmark and dashboard are entirely simulated. The NV sensor is treated as an error-free reference apart from white noise; the noise levels, error sizes and alarm rule are assumptions; metrics come from 300 runs per scenario at one operating point; the monitor assumes white Gaussian residual noise. Nothing in it is validated against real sensors, and it is not validated for safety or medical use.
- The fit and noise study use simple Gaussian noise on the spectrum. The separate electronics-chain model has shot, resistor and ADC noise but no laser, microwave or drift noise, so its sensitivities are idealised lower bounds. All its parameters are assumptions.
- The Arduino sketch was compiled locally (Arduino IDE tools, ESP32 board package 3.3.12, board "ESP32S3 Dev Module", no compiler warnings) but is not compiled in CI and has not run on the board yet. The default I2C pins 8 and 9 are an assumption about the board.

## Next steps

1. Compare transition strengths (ODMR amplitudes) with the published tool's output, and test the global fit on more noise seeds and field directions.
2. Real magnetometer on the ESP32-S3 with calibration, tilt compensation from the MPU-6050, and a live dashboard next to the simulated NV sensor.
3. Replay real recorded data in the dashboard through the same data format, and compare with the simulation. Add a third check (a third sensor or independent self-tests) so a failing sensor can be identified, and study recalibration policies (recalibrating on the fly can hide a slow fault).
4. Add technical noise (laser, microwave, drift) to the chain model and compare with published sensitivity figures.

## Background

Found by web search; the summaries were read, not every paper in full, and licences and maintenance of the tools are unchecked.

- Simulation tools: [SimOS](https://arxiv.org/html/2501.05922v1) (Python framework for optically addressable spins, QuTiP backend), [NV-ODMR-simulation](https://arxiv.org/pdf/2301.04106) (open-source Python, single NV and ensembles), [QDsiM](https://arxiv.org/html/2601.11649v1) (noise-aware digital twin; open-source status not confirmed).
- Vector magnetometry with four orientations and the bias-field requirement: [arXiv:2504.18478](https://arxiv.org/html/2504.18478v3). Earth-field resolution problem: [arXiv:2507.00215](https://arxiv.org/html/2507.00215v1).
- Applications: [NIST](https://www.nist.gov/noac/technology/magnetic-and-electric-fields/nv-center-magnetometry), [Fraunhofer IAF](https://www.iaf.fraunhofer.de/en/customers/quantum-systems/quantum-sensing.html), and a [2025 biosensing review](https://arxiv.org/pdf/2609.04733). Navigation and biomedical uses are mostly at prototype or research stage.

## License

MIT, see [LICENSE](LICENSE).
