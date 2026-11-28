"""Cross-checks of the simple 3x3 model against independent information.

Reference: Zhu, Losero, Galland, Goblot, arXiv:2301.04106 (Eq. 2-4 and Fig. 1).
"""
import numpy as np
import pytest

from nvsim import NV_AXES, odmr_spectrum, transition_freqs
from nvsim.hyperfine import A_PAR, energies_9x9
from nvsim.physics import A_PAR_MHZ, D_MHZ, GAMMA_MHZ_PER_MT


def test_constants_match_the_paper():
    assert D_MHZ == 2870.0                          # D_gs = 2.870 GHz at room temperature
    assert GAMMA_MHZ_PER_MT / 10 == pytest.approx(2.80, abs=0.01)   # gamma_NV = 2.80 MHz/G
    assert A_PAR_MHZ == abs(A_PAR)                  # 14N axial hyperfine 2.14 MHz


def test_paper_fig1b_axial_field_splitting():
    # Fig. 1b: static field B = 1.8 G along the NV axis; the figure marks the spacing
    # between the two triplet centres as 2*gamma_NV*B_par. 1.8 G = 0.18 mT.
    lo, hi = transition_freqs(0.18, 0.0)
    assert hi - lo == pytest.approx(2 * 2.80 * 1.8, abs=0.05)     # ~10.08 MHz
    # Read off the plotted peaks (about 2865 and 2875 MHz for the two centre lines):
    assert lo == pytest.approx(2865.0, abs=0.2)
    assert hi == pytest.approx(2875.0, abs=0.2)


def test_9x9_with_14N_reproduces_the_hyperfine_triplet():
    # Fig. 1a: zero field gives three lines about 2.14 MHz apart around 2870 MHz.
    e = energies_9x9(0.0, 0.0)
    # Compare against the 3x3 model + triplet offsets at zero field (centre 2870):
    transitions = np.sort([e[j] - e[i] for i in range(3) for j in range(3, 9)])
    for target in (2870 - A_PAR_MHZ, 2870.0, 2870 + A_PAR_MHZ):
        assert np.min(np.abs(transitions - target)) < 0.1, target


@pytest.mark.parametrize("b_par", [0.18, 1.0, 3.0])
def test_9x9_lines_match_triplet_approximation_on_axis(b_par):
    # On the axis the 9x9 transitions (nuclear spin conserved) should sit at
    # f = D +- gamma*B + {-A, 0, +A}, within the small A_perp / quadrupole corrections.
    e = energies_9x9(b_par, 0.0)
    diffs = np.array([e[j] - e[i] for i in range(9) for j in range(9) if j > i])
    lo, hi = transition_freqs(b_par, 0.0)
    for centre in (lo, hi):
        for off in (-A_PAR_MHZ, 0.0, A_PAR_MHZ):
            assert np.min(np.abs(diffs - (centre + off))) < 0.05, (centre, off)


def test_hyperfine_option_broadens_the_earth_field_feature():
    b_earth = np.array([0.03, 0.02, 0.04])   # ~54 uT
    f = np.linspace(2860, 2880, 4000)
    s1 = 1 - odmr_spectrum(f, b_earth, 0.3, 0.03, hyperfine=False)
    s3 = 1 - odmr_spectrum(f, b_earth, 0.3, 0.03, hyperfine=True)
    def width(s):
        above = f[s > s.max() / 2]
        return above.max() - above.min()
    # Measured at half maximum: about 3.1 MHz without and 6.0 MHz with the triplet, so the
    # hyperfine structure roughly doubles the width of the Earth-field feature.
    assert width(s3) > width(s1) + 2.0


def test_nv_axes_are_the_same_four_lines_as_the_published_convention():
    # Published code lists NV directions along [1 -1 1], [-1 1 1], [-1 -1 -1], [1 1 -1]
    # (per a summary of its comments). Compare as lines (up to sign).
    theirs = np.array([[1, -1, 1], [-1, 1, 1], [-1, -1, -1], [1, 1, -1]], float)
    theirs /= np.linalg.norm(theirs, axis=1)[:, None]
    for v in NV_AXES:
        assert max(abs(theirs @ v)) == pytest.approx(1.0)
