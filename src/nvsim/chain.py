"""Electronics chain behind a CW-ODMR magnetometer, original implementation (simulation only).

    fluorescence -> photodiode -> transimpedance amplifier (TIA) -> ADC -> lock-in -> field

Every parameter in `Chain` is an ILLUSTRATIVE assumption, not a measured or datasheet value.
Noise is white and Gaussian; technical noise (laser, microwave, drift) is not modelled, so the
sensitivities here are idealised lower bounds, far better than a real device would reach.

Sensitivity eta is defined so that the field uncertainty after integration time tau is
eta / sqrt(tau) (units: mT per root-second here, converted to nT/sqrt(Hz) for display).
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from .physics import GAMMA_MHZ_PER_MT, lorentzian

E_CHARGE = 1.602176634e-19   # C   (exact, SI definition)
K_B = 1.380649e-23           # J/K (exact, SI definition)
F_CENTRE = 2870.0            # MHz, any line centre works; only the offset matters here


@dataclass(frozen=True)
class Chain:
    i_dc_a: float = 1e-6      # mean photocurrent (assumption)
    r_f_ohm: float = 1e6      # TIA feedback resistor (assumption)
    temp_k: float = 300.0
    adc_bits: int = 16        # ADC resolution (assumption)
    adc_fs_v: float = 2.5     # ADC full scale (assumption)
    fs_hz: float = 2e5        # ADC sample rate (assumption)
    contrast: float = 0.01    # depth of ONE resolved dip, fraction of baseline (assumption)
    fwhm_mhz: float = 1.0     # dip full width at half maximum (assumption)

    @property
    def v_dc(self) -> float:
        return self.i_dc_a * self.r_f_ohm

    @property
    def lsb_v(self) -> float:
        return self.adc_fs_v / 2**self.adc_bits


# ---- noise densities, input-referred to the photocurrent, in A / sqrt(Hz) (single-sided) ----
def shot_density(c: Chain) -> float:
    return float(np.sqrt(2 * E_CHARGE * c.i_dc_a))


def johnson_density(c: Chain) -> float:
    return float(np.sqrt(4 * K_B * c.temp_k / c.r_f_ohm))


def quantisation_density(c: Chain) -> float:
    """ADC quantisation noise: LSB/sqrt(12) rms per sample, spread over the band fs/2."""
    return float(c.lsb_v / np.sqrt(12) / np.sqrt(c.fs_hz / 2) / c.r_f_ohm)


def total_density(c: Chain, include_quantisation: bool = True) -> float:
    parts = [shot_density(c), johnson_density(c)]
    if include_quantisation:
        parts.append(quantisation_density(c))
    return float(np.sqrt(sum(p**2 for p in parts)))


# ---- sensitivity -------------------------------------------------------------------------
def max_slope_per_mhz(contrast: float, fwhm_mhz: float) -> float:
    """Steepest slope of the signal 1 - C*L(f) of one Lorentzian dip: (3*sqrt(3)/4) * C / FWHM.

    Derived by hand: L = a^2/(x^2+a^2), a = FWHM/2; |dL/dx| peaks at x = a/sqrt(3).
    """
    return (3 * np.sqrt(3) / 4) * contrast / fwhm_mhz


def sensitivity_mt(c: Chain, noise: str = "total") -> float:
    """eta in mT*sqrt(s): ideal slope detection at the steepest point of one dip.

    noise: 'total' (shot + Johnson + quantisation), 'analog' (shot + Johnson), 'shot'.
    """
    dens = {"total": total_density(c), "analog": total_density(c, False), "shot": shot_density(c)}[noise]
    rel = dens / c.i_dc_a                      # relative noise density, per root-Hz
    slope = max_slope_per_mhz(c.contrast, c.fwhm_mhz)       # per MHz
    return float(rel / np.sqrt(2) / (slope * GAMMA_MHZ_PER_MT))


def shot_limit_closed_form_mt(c: Chain) -> float:
    """The textbook form (4/(3*sqrt(3))) * FWHM / (gamma * C * sqrt(R)), R = photoelectron rate."""
    rate = c.i_dc_a / E_CHARGE
    return float(4 / (3 * np.sqrt(3)) * c.fwhm_mhz / (GAMMA_MHZ_PER_MT * c.contrast * np.sqrt(rate)))


def to_nt_per_rthz(eta_mt: float) -> float:
    return eta_mt * 1e6


# ---- lock-in detection (frequency-modulated microwaves) ----------------------------------
def lockin_output(c: Chain, f_offset_mhz: float, depth_mhz: float, n_per_period: int = 4000) -> float:
    """Noiseless first-harmonic lock-in output for a microwave centred f_offset from the dip."""
    phase = 2 * np.pi * (np.arange(n_per_period) + 0.5) / n_per_period
    f = f_offset_mhz + depth_mhz * np.sin(phase)
    s = 1 - c.contrast * lorentzian(f, 0.0, c.fwhm_mhz)
    return float(2 * np.mean(s * np.sin(phase)))


def lockin_slope(c: Chain, depth_mhz: float, h: float = 1e-3) -> float:
    """Discriminator slope at the dip centre, in signal per MHz (the lock-in's 'gain')."""
    return (lockin_output(c, h, depth_mhz) - lockin_output(c, -h, depth_mhz)) / (2 * h)


def best_depth(c: Chain) -> float:
    """Modulation depth (MHz) that maximises the discriminator slope, found by a scan."""
    depths = np.linspace(0.05, 3.0, 119) * c.fwhm_mhz
    slopes = [abs(lockin_slope(c, d)) for d in depths]
    return float(depths[int(np.argmax(slopes))])


def simulate_lockin(c: Chain, n_periods: int, depth_mhz: float, f_mod_hz: float = 1e3,
                    trials: int = 200, seed: int = 0) -> dict:
    """Time-domain simulation: modulated signal + analog noise + real ADC rounding + demodulation.

    Returns the spread of the field estimates and eta = std * sqrt(tau).
    """
    n_per = int(round(c.fs_hz / f_mod_hz))
    if abs(n_per * f_mod_hz - c.fs_hz) > 1e-6:
        raise ValueError("fs must be an integer multiple of the modulation frequency")
    n = n_per * n_periods
    tau = n_periods / f_mod_hz
    t_phase = 2 * np.pi * (np.arange(n) % n_per + 0.5) / n_per
    f = depth_mhz * np.sin(t_phase)                       # sitting exactly on the line centre
    sig = c.v_dc * (1 - c.contrast * lorentzian(f, 0.0, c.fwhm_mhz))
    sigma_v = total_density(c, include_quantisation=False) * c.r_f_ohm * np.sqrt(c.fs_hz / 2)
    rng = np.random.default_rng(seed)
    v = sig[None, :] + rng.normal(0.0, sigma_v, size=(trials, n))
    v = np.clip(np.round(v / c.lsb_v) * c.lsb_v, 0.0, c.adc_fs_v)          # the ADC
    x = 2 * np.mean((v / c.v_dc) * np.sin(t_phase)[None, :], axis=1)       # lock-in
    df_mhz = x / lockin_slope(c, depth_mhz)
    db_mt = df_mhz / GAMMA_MHZ_PER_MT
    return {"tau_s": tau, "std_mt": float(np.std(db_mt)), "eta_mt": float(np.std(db_mt) * np.sqrt(tau))}


def with_bits(c: Chain, bits: int) -> Chain:
    return replace(c, adc_bits=bits)
