"""Recover a 3-axis field from an ODMR spectrum, and handle the symmetry ambiguity."""
from __future__ import annotations

import itertools

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks

from .physics import ensemble_freqs, odmr_spectrum


def oh_images(b_vec) -> np.ndarray:
    """All distinct images of b_vec under the 48 signed permutations of its components.

    The NV axes are the lines through the cube diagonals, and that set is invariant under
    all 48 symmetries of the cube. So the 8-dip spectrum of B is identical to that of each
    image: the spectrum alone cannot tell them apart.
    """
    b_vec = np.asarray(b_vec, float)
    images = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            images.append(np.array(signs) * b_vec[list(perm)])
    return np.unique(np.round(np.array(images), 12), axis=0)


def fit_field(freqs, signal, b_start, fwhm_mhz: float, contrast: float) -> np.ndarray:
    """Least-squares fit of the lab-frame field (mT) to a measured spectrum, from a start guess."""
    def residual(b):
        return odmr_spectrum(freqs, b, fwhm_mhz, contrast) - signal

    # Scale the parameters so one unit of x is 0.01 mT (steps of ~0.3 MHz): good conditioning.
    res = least_squares(lambda x: residual(x * 0.01), np.asarray(b_start, float) / 0.01,
                        x_scale=1.0, xtol=1e-12, ftol=1e-12)
    return res.x * 0.01


def resolve_with_bias(b_fit, b_bias) -> np.ndarray:
    """Pick the symmetry image of the fitted field that lies closest to the known bias field.

    Valid only if the signal field is much smaller than the bias field.
    """
    imgs = oh_images(b_fit)
    return imgs[np.argmin(np.linalg.norm(imgs - np.asarray(b_bias, float), axis=1))]


def find_dips(freqs, signal, n_dips: int = 8) -> np.ndarray:
    """Frequencies of the n most prominent dips (works when the dips are resolved)."""
    idx, props = find_peaks(1.0 - np.asarray(signal), prominence=0)
    if len(idx) < n_dips:
        raise ValueError(f"found only {len(idx)} dips, need {n_dips}: dips not resolved")
    top = idx[np.argsort(props["prominences"])[-n_dips:]]
    return np.sort(np.asarray(freqs)[top])


def multistart_fit(freqs, signal, fwhm_mhz: float, contrast: float, b_max_mt: float = 5.0,
                   n_starts: int = 40, seed: int = 0):
    """Global search without any prior knowledge of the field.

    Step 1: match the 8 measured dip positions to the model (smooth, low-dimensional) from
    many random starts. Step 2: refine on the full spectrum. Fitting the whole spectrum from
    a random start fails, because narrow dips give no gradient when the guess is far off.
    Returns (best_field, spectrum_cost). The result is only defined up to the 48 symmetry
    images, see `oh_images`.
    """
    dips = find_dips(freqs, signal)
    rng = np.random.default_rng(seed)
    best, best_cost = None, np.inf
    for _ in range(n_starts):
        start = rng.uniform(-b_max_mt, b_max_mt, 3)
        res = least_squares(lambda b: ensemble_freqs(b) - dips, start)
        if res.cost < best_cost:
            best, best_cost = res.x, res.cost
    b = fit_field(freqs, signal, best, fwhm_mhz, contrast)
    return b, float(np.sum((odmr_spectrum(freqs, b, fwhm_mhz, contrast) - signal) ** 2))
