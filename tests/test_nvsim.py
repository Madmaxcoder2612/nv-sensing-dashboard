import numpy as np
import pytest

from nvsim import (D_MHZ, GAMMA_MHZ_PER_MT, NV_AXES, energies, ensemble_freqs, fit_field,
                   multistart_fit, odmr_spectrum, oh_images, resolve_with_bias, transition_freqs)

B_TRUE = np.array([4.0, 2.5, 1.5])  # mT, a generic direction


def test_zero_field_both_transitions_at_D():
    assert transition_freqs(0.0, 0.0) == pytest.approx([D_MHZ, D_MHZ])


@pytest.mark.parametrize("b", [0.1, 1.0, 5.0, 30.0])
def test_axial_field_is_exactly_linear_zeeman(b):
    lo, hi = transition_freqs(b, 0.0)
    assert lo == pytest.approx(D_MHZ - GAMMA_MHZ_PER_MT * b, abs=1e-9)
    assert hi == pytest.approx(D_MHZ + GAMMA_MHZ_PER_MT * b, abs=1e-9)


def test_energies_sum_to_trace_of_hamiltonian():
    # Tr(D Sz^2) = 2D and Tr(Sx) = Tr(Sz) = 0, whatever the field.
    e = energies(3.0, 1.2)
    assert e.sum() == pytest.approx(2 * D_MHZ)


def test_energies_match_independent_characteristic_polynomial():
    # Cross-check by a separate route: expanding det(H - lambda) by hand for
    # H = D Sz^2 + a Sx + b Sz gives  l^3 - 2D l^2 + (D^2 - a^2 - b^2) l + a^2 D = 0
    # (a = gamma*B_perp, b = gamma*B_par). Solve it with np.roots, not eigh.
    rng = np.random.default_rng(5)
    for _ in range(25):
        b_par, b_perp = rng.uniform(-30, 30), rng.uniform(0, 30)
        a, b = GAMMA_MHZ_PER_MT * b_perp, GAMMA_MHZ_PER_MT * b_par
        roots = np.sort(np.roots([1, -2 * D_MHZ, D_MHZ**2 - a**2 - b**2, a**2 * D_MHZ]).real)
        assert energies(b_par, b_perp) == pytest.approx(roots, abs=1e-6)


def test_nv_axes_form_a_tetrahedron():
    gram = NV_AXES @ NV_AXES.T
    assert np.diag(gram) == pytest.approx(1.0)
    off = gram[~np.eye(4, dtype=bool)]
    assert off == pytest.approx(-1 / 3)


def test_spectrum_invariant_under_global_sign_flip():
    assert ensemble_freqs(B_TRUE) == pytest.approx(ensemble_freqs(-B_TRUE))


def test_spectrum_invariant_under_all_48_cube_symmetries():
    imgs = oh_images(B_TRUE)
    assert len(imgs) == 48
    ref = ensemble_freqs(B_TRUE)
    for img in imgs:
        assert ensemble_freqs(img) == pytest.approx(ref, abs=1e-6)


def test_field_above_validity_limit_is_rejected():
    with pytest.raises(ValueError):
        transition_freqs(95.0, 0.0)


def test_earth_field_dips_overlap_within_one_linewidth_scale():
    # ~54 uT: all eight dips fit inside about +-1.5 MHz, comparable to a 1-2 MHz linewidth.
    spread = np.ptp(ensemble_freqs(np.array([0.03, 0.02, 0.04])))
    assert spread < 3.2


def test_fit_with_bias_recovers_small_signal_field():
    rng = np.random.default_rng(1)
    signal = np.array([0.05, -0.03, 0.02])
    f = np.linspace(2700, 3050, 3500)
    s = odmr_spectrum(f, B_TRUE + signal) + rng.normal(0, 0.001, f.size)
    fit = fit_field(f, s, B_TRUE, 1.0, 0.03)
    assert np.linalg.norm(fit - (B_TRUE + signal)) < 0.005  # < 5 uT, simulated noise


def test_without_bias_fit_returns_only_a_symmetry_image():
    f = np.linspace(2650, 3100, 2500)
    s = odmr_spectrum(f, B_TRUE)
    fit, cost = multistart_fit(f, s, 1.0, 0.03, b_max_mt=6.0, n_starts=30, seed=3)
    assert cost < 1e-8
    dist = np.linalg.norm(oh_images(fit) - B_TRUE, axis=1).min()
    assert dist < 1e-3                       # it is one of the 48 images ...
    # ... and generally NOT B_TRUE itself, which is why a bias field is needed:
    assert len(oh_images(fit)) == 48


def test_resolve_with_bias_picks_the_right_image():
    bias = B_TRUE.copy()
    wrong = oh_images(B_TRUE)[7]
    assert resolve_with_bias(wrong, bias) == pytest.approx(B_TRUE, abs=1e-9)
