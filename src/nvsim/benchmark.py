"""Two-sensor benchmark: a simulated NV magnetometer against a simulated MEMS magnetometer.

Everything here is SIMULATED and every number is an ILLUSTRATIVE assumption. The goal is to show
how errors are generated, how faults are injected, how a cross-check monitor catches them (and
raises false alarms), and how calibration mitigates a sensor's systematic errors.

Units: field in microtesla (uT), time in seconds. Original implementation.

Model summary
- Truth: a slowly varying 3-axis field of up to about 28 uT.
- NV sensor: truth + white noise (sigma 1.0 uT per axis, an assumption informed by the noise study
  of the fitting code in this repo, where the median field error was about 1.4 uT at a signal to
  noise ratio of 30). No systematic error is assumed (the NV sensor is treated as the reference).
- MEMS sensor: soft-iron matrix * truth + hard-iron offset + slow drift + white noise (0.4 uT).
- Calibration: an affine map (3x3 matrix + offset) from MEMS output to NV output, fitted on a
  fault-free window at the start. The NV sensor is the reference.
- Monitor: residual r = NV - calibrated MEMS; statistic s = |r|^2 / sigma_r^2 (chi-square with 3 degrees
  of freedom for white noise); alarm when at least m of the last n samples exceed the threshold.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import chi2

FS_HZ = 10.0
DURATION_S = 120.0
N = int(FS_HZ * DURATION_S)
T = np.arange(N) / FS_HZ
CAL_SAMPLES = 300            # first 30 s, fault free, used to calibrate and to estimate sigma_r
ONSET_S = 60.0
ONSET = int(ONSET_S * FS_HZ)
ALPHA, M_OF_N, N_WIN = 0.01, 3, 5   # default operating point: per-sample false-exceed probability, m of n


@dataclass(frozen=True)
class Params:
    nv_sigma: float = 1.0
    mems_sigma: float = 0.4
    hard_iron: tuple = (9.0, -6.0, 4.0)
    soft_iron: tuple = ((1.04, 0.02, -0.01), (0.02, 0.97, 0.015), (-0.01, 0.015, 1.03))
    drift_per_s: tuple = (0.0005, -0.0004, 0.0003)   # normal slow drift, small; large drift is the 'drift' fault


@dataclass(frozen=True)
class Fault:
    """kind: offset, drift, gain, stuck, noise, spike, dropout (one sensor) or common_offset (both).

    magnitude: offset/common_offset/spike in uT, drift in uT per second (a ramp on the x axis),
    gain as a fraction (0.05 = 5 %), noise as a multiplier of the sensor's noise.
    sensor: 'nv' or 'mems'.
    """
    kind: str
    magnitude: float = 0.0
    sensor: str = "mems"
    spike_probability: float = 0.05


def truth_field(rich_calibration: bool = True) -> np.ndarray:
    """The field the sensors see.

    The first CAL_SAMPLES samples are the calibration phase. With rich_calibration=True the sensor
    is rotated through many orientations (a 30 uT vector sweeping most of the sphere), which is how
    magnetometers are really calibrated. With False the field only follows the slow operating
    sinusoids, which excite the axes poorly (a deliberately weak calibration).
    After the calibration phase the field is the slow operating signal (up to about 28 uT).
    """
    op = np.stack([20.0 * np.sin(2 * np.pi * T / 40),
                   16.0 * np.sin(2 * np.pi * T / 27 + 1.0),
                   12.0 * np.sin(2 * np.pi * T / 55 + 2.0)], axis=-1)
    if rich_calibration:
        t = T[:CAL_SAMPLES]
        lat = 1.2 * np.sin(2 * np.pi * t / 11)
        op[:CAL_SAMPLES] = 30.0 * np.stack([np.cos(2 * np.pi * t / 7) * np.cos(lat),
                                            np.sin(2 * np.pi * t / 7) * np.cos(lat),
                                            np.sin(lat)], axis=-1)
    return op


def simulate(fault: Fault | None, runs: int, seed: int, p: Params = Params(),
             rich_calibration: bool = True) -> dict:
    """Simulate `runs` independent runs. Returns arrays of shape (runs, N, 3) (truth: (N, 3))."""
    rng = np.random.default_rng(seed)
    truth = truth_field(rich_calibration)
    noise_nv = rng.normal(0.0, p.nv_sigma, (runs, N, 3))
    noise_m = rng.normal(0.0, p.mems_sigma, (runs, N, 3))
    nv = truth[None] + noise_nv
    soft = np.array(p.soft_iron)
    mems = ((truth @ soft.T) + np.array(p.hard_iron) + T[:, None] * np.array(p.drift_per_s))[None] + noise_m

    if fault is not None:
        k = fault.kind
        targets = {"nv": (nv, noise_nv), "mems": (mems, noise_m)}
        if k == "common_offset":
            for arr in (nv, mems):
                arr[:, ONSET:, 0] += fault.magnitude
        else:
            x, nz = targets[fault.sensor]
            if k == "offset":
                x[:, ONSET:, 0] += fault.magnitude
            elif k == "drift":
                x[:, ONSET:, 0] += fault.magnitude * (T[ONSET:] - ONSET_S)
            elif k == "gain":
                x[:, ONSET:, :] *= 1.0 + fault.magnitude
            elif k == "stuck":
                x[:, ONSET:, :] = x[:, ONSET - 1:ONSET, :]
            elif k == "noise":
                x[:, ONSET:, :] += (fault.magnitude - 1.0) * nz[:, ONSET:, :]
            elif k == "spike":
                hit = rng.random((runs, N)) < fault.spike_probability
                hit[:, :ONSET] = False
                d = rng.normal(size=(runs, N, 3))
                d /= np.linalg.norm(d, axis=-1, keepdims=True)
                x += hit[..., None] * fault.magnitude * d
            elif k == "dropout":
                x[:, ONSET:, :] = 0.0
            else:
                raise ValueError(f"unknown fault kind {k!r}")
    return {"truth": truth, "nv": nv, "mems_raw": mems}


def fit_affine(mems_raw: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Least-squares map [mems, 1] @ W ~ reference. mems_raw, reference: (n, 3). Returns W (4, 3)."""
    a = np.concatenate([mems_raw, np.ones((len(mems_raw), 1))], axis=1)
    w, *_ = np.linalg.lstsq(a, reference, rcond=None)
    return w


def apply_affine(mems_raw: np.ndarray, w: np.ndarray) -> np.ndarray:
    a = np.concatenate([mems_raw, np.ones(mems_raw.shape[:-1] + (1,))], axis=-1)
    return a @ w


def calibrate(data: dict) -> np.ndarray:
    """Calibrate every run on the fault-free window. Returns mems_cal with shape (runs, N, 3)."""
    runs = data["nv"].shape[0]
    cal = np.empty_like(data["mems_raw"])
    for i in range(runs):
        w = fit_affine(data["mems_raw"][i, :CAL_SAMPLES], data["nv"][i, :CAL_SAMPLES])
        cal[i] = apply_affine(data["mems_raw"][i], w)
    return cal


def residual_variance(nv: np.ndarray, mems_cal: np.ndarray) -> np.ndarray:
    """Per-axis residual variance sigma_r^2 per run, estimated on the fault-free window. Shape (runs, 1)."""
    r = nv - mems_cal
    return np.mean(r[:, :CAL_SAMPLES, :] ** 2, axis=(1, 2))[:, None]


def monitor_statistic(nv: np.ndarray, mems: np.ndarray, sigma2: np.ndarray | None = None) -> np.ndarray:
    """s = |NV - MEMS|^2 / sigma_r^2.

    sigma2 defaults to the variance of this very residual on the fault-free window. To judge an
    UNCALIBRATED sensor against the calibrated noise level, pass the calibrated variance.
    """
    r = nv - mems
    if sigma2 is None:
        sigma2 = np.mean(r[:, :CAL_SAMPLES, :] ** 2, axis=(1, 2))[:, None]
    return np.sum(r ** 2, axis=-1) / sigma2


def threshold(alpha: float) -> float:
    return float(chi2.isf(alpha, 3))


def alarm_state(s: np.ndarray, alpha: float = ALPHA, m: int = M_OF_N, n: int = N_WIN) -> np.ndarray:
    """Alarm when at least m of the last n samples exceed the threshold."""
    exceed = (s > threshold(alpha)).astype(int)
    c = np.cumsum(exceed, axis=-1)
    lagged = np.zeros_like(c)
    lagged[..., n:] = c[..., :-n]
    return (c - lagged) >= m


def false_alarm_rate_per_hour(alpha: float, m: int = M_OF_N, n: int = N_WIN, fs: float = FS_HZ) -> float:
    """Exact rate of new false alarms per hour for white noise.

    Exceedances are independent with probability alpha. The state is the last n exceed bits
    (2**n states); the rate is the stationary probability of a step from no-alarm to alarm.
    """
    ns = 2 ** n
    mask = ns - 1
    pop = np.array([bin(s).count("1") for s in range(ns)])
    p = np.zeros((ns, ns))
    for s in range(ns):
        p[s, (s << 1) & mask] += 1 - alpha
        p[s, ((s << 1) | 1) & mask] += alpha
    a = p.T - np.eye(ns)
    a[-1, :] = 1.0
    b = np.zeros(ns)
    b[-1] = 1.0
    pi = np.linalg.solve(a, b)
    rate = 0.0
    for s in range(ns):
        if pop[s] < m:
            for bit, pb in ((0, 1 - alpha), (1, alpha)):
                if pop[((s << 1) | bit) & mask] >= m:
                    rate += pi[s] * pb
    return float(rate * fs * 3600.0)


def evaluate(s: np.ndarray, alpha: float = ALPHA, m: int = M_OF_N, n: int = N_WIN) -> dict:
    """Metrics for one scenario.

    p_alarm_after_onset: fraction of runs with any alarm after the fault starts. For a fault-free
    scenario this is the nuisance (false alarm) level over the same window, so compare the two.
    median_latency_s: median time from onset to first alarm among runs that alarmed.
    false_alarm_run_fraction: fraction of runs that alarmed BEFORE the fault started.
    """
    al = alarm_state(s, alpha, m, n)
    pre = al[:, :ONSET].any(axis=1)
    post = al[:, ONSET:]
    detected = post.any(axis=1)
    first = np.argmax(post, axis=1)
    lat = first[detected] / FS_HZ
    return {"p_alarm_after_onset": float(detected.mean()),
            "median_latency_s": float(np.median(lat)) if detected.any() else None,
            "false_alarm_run_fraction": float(pre.mean())}


def observed_false_alarms_per_hour(s: np.ndarray, alpha: float = ALPHA, m: int = M_OF_N,
                                   n: int = N_WIN) -> float:
    """New alarms per hour counted in FAULT-FREE runs (compare with the nominal exact rate)."""
    al = alarm_state(s, alpha, m, n)
    rises = int(np.sum(al[:, 1:] & ~al[:, :-1]))
    return rises / (s.shape[0] * s.shape[1] / FS_HZ / 3600.0)


def error_budget(p: Params = Params(), mems_cal: np.ndarray | None = None) -> dict:
    """RMS vector error contributions in uT: how each sensor's errors are generated."""
    truth = truth_field()
    soft_err = (truth @ (np.array(p.soft_iron) - np.eye(3)).T)
    drift = T[:, None] * np.array(p.drift_per_s)
    out = {
        "MEMS hard-iron offset": float(np.linalg.norm(p.hard_iron)),
        "MEMS soft-iron distortion": float(np.sqrt(np.mean(np.sum(soft_err ** 2, axis=-1)))),
        "MEMS drift": float(np.sqrt(np.mean(np.sum(drift ** 2, axis=-1)))),
        "MEMS noise": float(p.mems_sigma * np.sqrt(3)),
        "NV noise": float(p.nv_sigma * np.sqrt(3)),
    }
    if mems_cal is not None:
        out["MEMS after calibration"] = float(np.sqrt(np.mean(np.sum((mems_cal - truth) ** 2, axis=-1))))
    return out
