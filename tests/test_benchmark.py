"""Two-sensor benchmark: error generation, calibration, fault injection and the monitor (simulated)."""
import numpy as np
import pytest

from nvsim.benchmark import (ALPHA, CAL_SAMPLES, FS_HZ, M_OF_N, N, N_WIN, ONSET, Fault, Params,
                             alarm_state, calibrate, error_budget, evaluate,
                             false_alarm_rate_per_hour, monitor_statistic,
                             observed_false_alarms_per_hour, residual_variance, simulate, threshold,
                             truth_field)


def scenario(fault, runs=300, seed=2, rich=True):
    d = simulate(fault, runs, seed, rich_calibration=rich)
    cal = calibrate(d)
    return d, cal, monitor_statistic(d["nv"], cal)


def test_calibration_phase_rotates_a_constant_magnitude_vector():
    truth = truth_field(rich_calibration=True)
    assert np.linalg.norm(truth[:CAL_SAMPLES], axis=1) == pytest.approx(30.0)
    assert np.max(np.linalg.norm(truth[CAL_SAMPLES:], axis=1)) < 30.0


def test_noiseless_calibration_recovers_the_truth_exactly():
    p = Params(nv_sigma=0.0, mems_sigma=0.0, drift_per_s=(0.0, 0.0, 0.0))
    d = simulate(None, 2, 0, p)
    cal = calibrate(d)
    assert cal[0] == pytest.approx(d["truth"], abs=1e-6)


def test_raw_mems_error_is_large_and_calibration_removes_it():
    d, cal, _ = scenario(None, runs=50)
    err = lambda x: np.sqrt(np.mean(np.sum((x - d["truth"]) ** 2, axis=-1)))
    assert err(d["mems_raw"][0]) > 8.0          # hard + soft iron: about 12 uT
    assert err(cal[0]) < 1.2                    # after calibration: below the NV noise level


def test_error_budget_matches_the_model():
    b = error_budget()
    assert b["MEMS hard-iron offset"] == pytest.approx(np.linalg.norm((9.0, -6.0, 4.0)))
    assert b["NV noise"] == pytest.approx(np.sqrt(3))
    assert b["MEMS noise"] == pytest.approx(0.4 * np.sqrt(3))


def test_monitor_statistic_is_close_to_chi_square_after_good_calibration():
    _, _, s = scenario(None, runs=400, seed=1)
    after = s[:, CAL_SAMPLES:]
    assert 2.9 < after.mean() < 3.25                       # chi-square(3) has mean 3
    assert 0.007 < (after > threshold(ALPHA)).mean() < 0.016   # nominal 0.01


def test_false_alarm_formula_matches_simulation():
    alpha = 0.2                                           # large, so simulation sees many events
    rng = np.random.default_rng(0)
    ex = rng.random(1_500_000) < alpha
    c = np.cumsum(ex)
    lag = np.zeros_like(c)
    lag[N_WIN:] = c[:-N_WIN]
    al = (c - lag) >= M_OF_N
    sim = np.sum(al[1:] & ~al[:-1]) / len(ex) * FS_HZ * 3600
    assert sim == pytest.approx(false_alarm_rate_per_hour(alpha), rel=0.05)


def test_false_alarm_rate_falls_as_the_threshold_rises():
    rates = [false_alarm_rate_per_hour(a) for a in (0.1, 0.03, 0.01, 0.003, 0.001)]
    assert all(a > b for a, b in zip(rates, rates[1:]))


def test_persistence_filter_ignores_a_single_spike_but_not_a_burst():
    s = np.zeros((1, 50))
    s[0, 20] = 1e6
    assert not alarm_state(s).any()
    s[0, 20:23] = 1e6
    assert alarm_state(s)[0, 22]


def test_large_offset_is_caught_fast():
    _, _, s = scenario(Fault("offset", 3.0))
    e = evaluate(s)
    assert e["p_alarm_after_onset"] > 0.99 and e["median_latency_s"] < 2.0


def test_tiny_offset_is_not_reliably_caught():
    # Documented limit: a 0.3 uT offset is far below the 1.1 uT residual noise.
    _, _, s = scenario(Fault("offset", 0.3))
    assert evaluate(s)["p_alarm_after_onset"] < 0.1


def test_small_gain_error_is_nearly_invisible_but_large_one_is_caught():
    assert evaluate(scenario(Fault("gain", 0.02))[2])["p_alarm_after_onset"] < 0.1
    assert evaluate(scenario(Fault("gain", 0.10))[2])["p_alarm_after_onset"] > 0.95


def test_slow_drift_is_caught_only_after_a_long_delay():
    e = evaluate(scenario(Fault("drift", 0.05))[2])
    assert e["p_alarm_after_onset"] > 0.95 and e["median_latency_s"] > 20.0


def test_common_cause_fault_is_not_detected():
    # The same offset on BOTH outputs cancels in the residual: the monitor is blind to it.
    e = evaluate(scenario(Fault("common_offset", 5.0))[2])
    assert e["p_alarm_after_onset"] < 0.1


def test_monitor_cannot_tell_which_sensor_failed():
    s_mems = scenario(Fault("offset", 3.0, "mems"))[2][:, ONSET + 50:].mean()
    s_nv = scenario(Fault("offset", 3.0, "nv"))[2][:, ONSET + 50:].mean()
    assert evaluate(scenario(Fault("offset", 3.0, "nv"))[2])["p_alarm_after_onset"] > 0.99
    assert s_nv == pytest.approx(s_mems, rel=0.1)          # same signature either way


def test_intermittent_spikes_are_only_partly_caught_by_the_persistence_rule():
    p = evaluate(scenario(Fault("spike", 10.0))[2])["p_alarm_after_onset"]
    assert 0.2 < p < 0.8


def test_poor_calibration_motion_raises_false_alarms_well_above_good_calibration():
    good = observed_false_alarms_per_hour(scenario(None, runs=600, seed=5, rich=True)[2])
    poor = observed_false_alarms_per_hour(scenario(None, runs=600, seed=5, rich=False)[2])
    assert poor > 5 * good


def test_uncalibrated_mems_alarms_almost_continuously():
    d, cal, _ = scenario(None, runs=50)
    s_raw = monitor_statistic(d["nv"], d["mems_raw"], residual_variance(d["nv"], cal))
    assert alarm_state(s_raw).mean() > 0.95
