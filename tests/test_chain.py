import numpy as np
import pytest

from nvsim.chain import (Chain, best_depth, johnson_density, lockin_output, lockin_slope,
                         max_slope_per_mhz, quantisation_density, sensitivity_mt,
                         shot_density, shot_limit_closed_form_mt, simulate_lockin, total_density,
                         with_bits)
from nvsim.physics import lorentzian

C = Chain()


def test_max_slope_matches_numerical_derivative():
    f = np.linspace(-5, 5, 2_000_001)
    sig = 1 - C.contrast * lorentzian(f, 0.0, C.fwhm_mhz)
    numeric = np.max(np.abs(np.gradient(sig, f)))
    assert numeric == pytest.approx(max_slope_per_mhz(C.contrast, C.fwhm_mhz), rel=1e-4)


def test_shot_limited_sensitivity_equals_closed_form():
    # Two separate routes (slope + noise density vs the textbook closed form) must agree.
    assert sensitivity_mt(C, "shot") == pytest.approx(shot_limit_closed_form_mt(C), rel=1e-9)


def test_noise_densities_match_hand_values():
    assert shot_density(C) == pytest.approx(5.66e-13, rel=0.01)      # sqrt(2 e 1 uA)
    assert johnson_density(C) == pytest.approx(1.287e-13, rel=0.01)  # sqrt(4 k 300 K / 1 Mohm)


def test_johnson_equals_shot_noise_at_the_crossover_current():
    # 2 e I = 4 k T / R  ->  I = 2 k T / (e R)  (about 52 nA for 1 Mohm at 300 K)
    from nvsim.chain import E_CHARGE, K_B
    i_x = 2 * K_B * C.temp_k / (E_CHARGE * C.r_f_ohm)
    c = Chain(i_dc_a=i_x)
    assert shot_density(c) == pytest.approx(johnson_density(c), rel=1e-12)
    assert i_x == pytest.approx(51.7e-9, rel=0.01)


def test_each_extra_adc_bit_halves_quantisation_noise():
    assert quantisation_density(with_bits(C, 13)) == pytest.approx(quantisation_density(with_bits(C, 12)) / 2)


def test_total_noise_is_at_least_each_part():
    assert total_density(C) > max(shot_density(C), johnson_density(C), quantisation_density(C))


def test_sensitivity_never_improves_with_fewer_bits():
    etas = [sensitivity_mt(with_bits(C, b)) for b in range(8, 19)]
    assert all(a >= b for a, b in zip(etas, etas[1:]))


def test_lockin_output_is_zero_on_resonance_and_odd():
    d = 0.35
    assert lockin_output(C, 0.0, d) == pytest.approx(0.0, abs=1e-12)
    assert lockin_output(C, 0.3, d) == pytest.approx(-lockin_output(C, -0.3, d), rel=1e-9)
    assert lockin_output(C, 0.3, d) * lockin_output(C, -0.3, d) < 0   # sign flips across the line


def test_best_modulation_depth_is_a_fraction_of_the_linewidth():
    assert 0.2 * C.fwhm_mhz < best_depth(C) < 0.6 * C.fwhm_mhz


@pytest.mark.parametrize("bits,upper", [(16, 1.30), (12, 1.40)])
def test_lockin_simulation_agrees_with_analytic_model_when_adc_is_fine(bits, upper):
    # Measured: the simulated lock-in is about 12-19 % worse than the ideal steepest-slope
    # estimate, because it only uses the first harmonic. Never better than the ideal one.
    c = with_bits(C, bits)
    sim = simulate_lockin(c, 40, best_depth(c), trials=300, seed=1)["eta_mt"]
    ratio = sim / sensitivity_mt(c)
    assert 1.0 < ratio < upper


def test_white_quantisation_noise_model_breaks_down_at_8_bits():
    # Known limitation, documented on purpose: when the ADC step is much larger than the analog
    # noise, quantisation error is not white, and the formula overestimates the noise (here the
    # simulation is about 2.5 times better than the formula).
    c = with_bits(C, 8)
    sim = simulate_lockin(c, 40, best_depth(c), trials=300, seed=1)["eta_mt"]
    assert sim / sensitivity_mt(c) < 0.6


def test_lockin_requires_integer_samples_per_modulation_period():
    with pytest.raises(ValueError):
        simulate_lockin(C, 10, 0.35, f_mod_hz=3e3)   # 2e5 / 3e3 is not an integer
