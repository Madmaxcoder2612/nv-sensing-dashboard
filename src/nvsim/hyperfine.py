"""Full 9x9 NV ground-state model with the 14N nucleus, built from Eq. (2)-(4) of
Zhu, Losero, Galland, Goblot, arXiv:2301.04106, used only as a cross-check of the 3x3 model.

Original implementation from the published equations (no code taken from the authors'
GPL-3.0 repository). Magnetic field only: no electric field or strain.
Units: mT and MHz. Basis: electron spin (3) x nuclear spin (3).
"""
from __future__ import annotations

import numpy as np

from .physics import D_MHZ, GAMMA_MHZ_PER_MT, SX, SZ

SY = (1 / np.sqrt(2)) * np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]])
I3 = np.eye(3, dtype=complex)

A_PAR = -2.14      # MHz, axial hyperfine (14N)
A_PERP = -2.7      # MHz, transverse hyperfine
P_QUAD = -4.95     # MHz, nuclear quadrupole
GAMMA_N_MHZ_PER_MT = 0.31e-3 * 10   # 0.31 kHz/G -> MHz/mT


def hamiltonian_9x9(b_par: float, b_perp: float) -> np.ndarray:
    z2 = SZ @ SZ
    h = D_MHZ * np.kron(z2 - (2 / 3) * I3, I3)                                     # zero-field splitting
    h += GAMMA_MHZ_PER_MT * (b_perp * np.kron(SX, I3) + b_par * np.kron(SZ, I3))   # electron Zeeman
    h += A_PAR * np.kron(SZ, SZ) + A_PERP * (np.kron(SX, SX) + np.kron(SY, SY))    # hyperfine
    h += P_QUAD * np.kron(I3, z2 - (2 / 3) * I3)                                   # quadrupole
    h += GAMMA_N_MHZ_PER_MT * (b_perp * np.kron(I3, SX) + b_par * np.kron(I3, SZ)) # nuclear Zeeman
    return h


def energies_9x9(b_par: float, b_perp: float) -> np.ndarray:
    return np.linalg.eigvalsh(hamiltonian_9x9(b_par, b_perp))
