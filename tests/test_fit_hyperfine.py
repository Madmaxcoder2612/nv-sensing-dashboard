"""Fitting with the 14N hyperfine triplet model, including its limits (all simulated data)."""
import numpy as np
import pytest

from nvsim import (fit_field, multistart_fit, odmr_spectrum, resolve_with_bias)
from nvsim.fit import find_dips
from nvsim.physics import A_PAR_MHZ, ensemble_freqs, ensemble_lines

B_BIAS = np.array([4.0, 2.5, 1.5])               # mT
DIRECTION = np.array([0.8, -0.5, 0.33]) / np.linalg.norm([0.8, -0.5, 0.33])
F = np.linspace(2700, 3050, 3500)


def triplet_data(signal_ut, noise, seed, fwhm=1.0):
    truth = B_BIAS + DIRECTION * signal_ut / 1000
    rng = np.random.default_rng(seed)
    return truth, odmr_spectrum(F, truth, fwhm, 0.03, hyperfine=True) + rng.normal(0, noise, F.size)


def test_24_lines_are_the_8_centres_plus_minus_the_hyperfine_offset():
    lines = ensemble_lines(B_BIAS, hyperfine=True)
    assert len(lines) == 24
    centres = ensemble_freqs(B_BIAS)
    for c in centres:
        for off in (-A_PAR_MHZ, 0.0, A_PAR_MHZ):
            assert np.min(np.abs(lines - (c + off))) < 1e-9


def test_triplet_model_is_more_accurate_than_single_line_model_on_triplet_data():
    # Measured while building this: about 2.5 uT vs 4.9 uT median at a 20 uT signal.
    et, es = [], []
    for seed in range(8):
        truth, s = triplet_data(20, 0.001, 200 + seed)
        et.append(np.linalg.norm(fit_field(F, s, B_BIAS, 1.0, 0.03, hyperfine=True) - truth))
        es.append(np.linalg.norm(fit_field(F, s, B_BIAS, 1.0, 0.03, hyperfine=False) - truth))
    assert np.median(et) < np.median(es)
    assert np.median(et) * 1000 < 6.0


def test_local_fit_locks_onto_wrong_hyperfine_component_for_large_signals():
    # Documented limitation: started from the bias field, a signal of about 60 uT is more than
    # half the triplet spacing (2.14 MHz = 76 uT), so the fit settles on a neighbouring component.
    errs = []
    for seed in range(4):
        truth, s = triplet_data(60, 0.001, 200 + seed)
        errs.append(np.linalg.norm(fit_field(F, s, B_BIAS, 1.0, 0.03, hyperfine=True) - truth) * 1000)
    assert np.median(errs) > 50.0


@pytest.mark.parametrize("seed", [0, 1])
def test_global_fit_with_triplets_recovers_a_large_signal_under_noise(seed):
    truth, s = triplet_data(60, 0.001, 400 + seed)
    fit, _ = multistart_fit(F, s, 1.0, 0.03, b_max_mt=6.0, n_starts=30, seed=seed, hyperfine=True)
    assert np.linalg.norm(resolve_with_bias(fit, B_BIAS) - truth) * 1000 < 10.0


def test_global_fit_single_line_survives_noise_after_smoothing():
    # Regression test: without smoothing, noise spikes were mistaken for dips.
    truth = B_BIAS + DIRECTION * 0.06
    rng = np.random.default_rng(300)
    s = odmr_spectrum(F, truth, 1.0, 0.03) + rng.normal(0, 0.001, F.size)
    fit, _ = multistart_fit(F, s, 1.0, 0.03, b_max_mt=6.0, n_starts=20, seed=0)
    assert np.linalg.norm(resolve_with_bias(fit, B_BIAS) - truth) * 1000 < 5.0


def test_find_dips_with_smoothing_locates_the_true_centres_in_noise():
    truth = B_BIAS + DIRECTION * 0.06
    rng = np.random.default_rng(300)
    s = odmr_spectrum(F, truth, 1.0, 0.03) + rng.normal(0, 0.001, F.size)
    found = find_dips(F, s, 8, smooth_mhz=0.5)
    assert found == pytest.approx(ensemble_freqs(truth), abs=0.5)
