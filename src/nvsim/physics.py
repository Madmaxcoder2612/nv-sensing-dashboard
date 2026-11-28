"""Ground-state physics of the NV centre in diamond (spin-1), original implementation.

Units: magnetic field in mT, frequency in MHz.

Hamiltonian in the NV frame (z along the NV axis), Planck constant divided out:
    H = D * Sz^2 + gamma * (Bx*Sx + By*Sy + Bz*Sz)
(the code rotates about the NV axis so that By = 0). Only the magnetic part is modelled: no strain or electric field, and the nitrogen hyperfine
structure only through the optional triplet approximation in `odmr_spectrum` (cross-checked
against a full 9x9 model in hyperfine.py). Valid below the ground-state level crossing
near D/gamma ~ 100 mT.

D and gamma agree with the values in Zhu et al. 2023 (arXiv:2301.04106); see the README
"Cross-check" section for what was and was not compared.
"""
from __future__ import annotations

import numpy as np

D_MHZ = 2870.0          # zero-field splitting at room temperature (Zhu et al. 2023, arXiv:2301.04106)
MU_B_OVER_H = 13.99625  # Bohr magneton / h in MHz per mT (CODATA, 13.996 GHz/T)
G_NV = 2.0028           # NV electron g-factor, 2.0028 +- 0.0003 (Loubser and van Wyk, 1978, as quoted in NV reviews)
GAMMA_MHZ_PER_MT = G_NV * MU_B_OVER_H   # = 28.03 MHz/mT = 2.80 MHz/G, as in Zhu et al. 2023
# 14N hyperfine splitting of each line (Zhu et al. 2023, Eq. 4): lines at +-A_PAR_MHZ and 0.
A_PAR_MHZ = 2.14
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


def ensemble_lines(b_vec, hyperfine: bool = False, axes: np.ndarray = NV_AXES) -> np.ndarray:
    """All line positions in MHz, sorted: 8 centres, or 24 with the three 14N hyperfine
    components (-A, 0, +A) of each centre."""
    centres = ensemble_freqs(b_vec, axes)
    if not hyperfine:
        return centres
    return np.sort((centres[:, None] + np.array([-A_PAR_MHZ, 0.0, A_PAR_MHZ])[None, :]).ravel())


def lorentzian(f, f0, fwhm):
    """Unit-height Lorentzian line."""
    half = fwhm / 2
    return half**2 / ((f - f0) ** 2 + half**2)


def odmr_spectrum(freqs, b_vec, fwhm_mhz: float = 1.0, contrast: float = 0.03,
                  axes: np.ndarray = NV_AXES, hyperfine: bool = False) -> np.ndarray:
    """Normalised ensemble ODMR signal (1.0 = no dip) on a frequency grid.

    ASSUMPTIONS (illustrative, not measured): equal population of the four orientations,
    equal depth per dip (contrast / 4 each, so the total depth is `contrast`), identical
    Lorentzian lines with full width `fwhm_mhz`.

    hyperfine=True splits every dip into three equal lines at -A, 0, +A (A = 2.14 MHz, the
    14N hyperfine parameter). This is the nuclear-spin-conserving approximation; it is checked
    against a full 9x9 diagonalisation in tests/test_crosscheck.py. Default is False because
    the fit in fit.py was developed for single lines.
    """
    freqs = np.asarray(freqs, float)
    dips = ensemble_freqs(b_vec, axes)
    offsets = (-A_PAR_MHZ, 0.0, A_PAR_MHZ) if hyperfine else (0.0,)
    depth = contrast / 4 / len(offsets)
    signal = np.ones_like(freqs)
    for f0 in dips:
        for off in offsets:
            signal -= depth * lorentzian(freqs, f0 + off, fwhm_mhz)
    return signal
