"""Ground-state physics of the NV centre in diamond (spin-1), original implementation.

Units: magnetic field in mT, frequency in MHz.

Hamiltonian in the NV frame (z along the NV axis), Planck constant divided out:
    H = D * Sz^2 + gamma * (Bx*Sx + By*Sy + Bz*Sz)
(the code rotates about the NV axis so that By = 0). Only the magnetic part is modelled: no strain, electric field, or the nitrogen hyperfine
structure. Valid below the ground-state level crossing near D/gamma ~ 100 mT.

D and gamma are standard textbook values (D ~ 2.87 GHz zero-field splitting,
gamma ~ 28.02 GHz/T for the electron spin). They have NOT yet been cross-checked against
a published tool in this repo; see the README "Next steps".
"""
from __future__ import annotations

import numpy as np

D_MHZ = 2870.0          # zero-field splitting
GAMMA_MHZ_PER_MT = 28.0249   # electron gyromagnetic ratio / 2pi (2.8025 MHz per gauss)
MAX_FIELD_MT = 90.0     # stay safely below the ground-state level anti-crossing (~100 mT)

# Spin-1 operators
_S2 = 1 / np.sqrt(2)
SX = _S2 * np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex)
SZ = np.diag([1.0, 0.0, -1.0]).astype(complex)

# The four NV orientations: the <111> directions of the diamond lattice.
NV_AXES = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float) / np.sqrt(3)


def energies(b_par, b_perp) -> np.ndarray:
    """Three ground-state energies in MHz (ascending) for field components along / across the NV axis.

    Accepts scalars or arrays (broadcast together); returns shape (..., 3).
    """
    b_par, b_perp = np.broadcast_arrays(np.asarray(b_par, float), np.asarray(b_perp, float))
    if np.any(np.hypot(b_par, b_perp) > MAX_FIELD_MT):
        raise ValueError(f"field above {MAX_FIELD_MT} mT: model not valid near the level anti-crossing")
    h = (D_MHZ * (SZ @ SZ)
         + GAMMA_MHZ_PER_MT * (b_perp[..., None, None] * SX + b_par[..., None, None] * SZ))
    return np.linalg.eigvalsh(h)


def transition_freqs(b_par, b_perp) -> np.ndarray:
    """The two microwave transition frequencies (lower, upper) from the lowest level, in MHz.

    Shape (..., 2). They are symmetric in b_par -> -b_par, which is the root of the
    sign ambiguity discussed in the README.
    """
    e = energies(b_par, b_perp)
    return e[..., 1:] - e[..., :1]


def axis_components(b_vec, axes: np.ndarray = NV_AXES):
    """Split a lab-frame field vector (mT) into (parallel, perpendicular) parts for each NV axis."""
    b_vec = np.asarray(b_vec, float)
    par = axes @ b_vec
    perp = np.sqrt(np.maximum(b_vec @ b_vec - par**2, 0.0))
    return par, perp


def ensemble_freqs(b_vec, axes: np.ndarray = NV_AXES) -> np.ndarray:
    """All 8 resonance frequencies (4 NV orientations x 2 transitions), sorted ascending, in MHz."""
    par, perp = axis_components(b_vec, axes)
    return np.sort(transition_freqs(par, perp).ravel())


def lorentzian(f, f0, fwhm):
    """Unit-height Lorentzian line."""
    half = fwhm / 2
    return half**2 / ((f - f0) ** 2 + half**2)


def odmr_spectrum(freqs, b_vec, fwhm_mhz: float = 1.0, contrast: float = 0.03,
                  axes: np.ndarray = NV_AXES) -> np.ndarray:
    """Normalised ensemble ODMR signal (1.0 = no dip) on a frequency grid.

    ASSUMPTIONS (illustrative, not measured): equal population of the four orientations,
    equal depth per dip (contrast / 4 each, so the total depth is `contrast`), identical
    Lorentzian lines with full width `fwhm_mhz`.
    """
    freqs = np.asarray(freqs, float)
    dips = ensemble_freqs(b_vec, axes)
    signal = np.ones_like(freqs)
    for f0 in dips:
        signal -= (contrast / 4) * lorentzian(freqs, f0, fwhm_mhz)
    return signal
