"""Generate the figures and numbers in the README.

Usage:  python -m nvsim.run [--out results]
All results are simulated. Linewidth (1 MHz) and contrast (3 %) are illustrative assumptions.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .fit import fit_field
from .physics import GAMMA_MHZ_PER_MT, ensemble_freqs, odmr_spectrum, transition_freqs

FWHM, CONTRAST = 1.0, 0.03
B_BIAS = np.array([4.0, 2.5, 1.5])   # mT, generic direction (assumption)


def fig_zeeman(out: Path) -> None:
    b = np.linspace(0, 10, 200)
    fig, ax = plt.subplots(figsize=(6, 3.8))
    for perp, style in [(0.0, "-"), (2.0, "--")]:
        f = transition_freqs(b, perp)
        ax.plot(b, f[:, 0], style, color="C0", label=f"lower, B_perp={perp:g} mT")
        ax.plot(b, f[:, 1], style, color="C3", label=f"upper, B_perp={perp:g} mT")
    ax.set_xlabel("field along NV axis B_par (mT)")
    ax.set_ylabel("transition frequency (MHz)")
    ax.set_title("Single NV: Zeeman splitting")
    ax.legend(fontsize=7)
    fig.savefig(out / "zeeman_single.png", dpi=120, bbox_inches="tight")
    plt.close(fig)


def fig_spectra(out: Path) -> dict:
    f = np.linspace(2650, 3100, 4000)
    rng = np.random.default_rng(0)
    s = odmr_spectrum(f, B_BIAS, FWHM, CONTRAST) + rng.normal(0, 0.0005, f.size)
    fig, axs = plt.subplots(2, 1, figsize=(7, 5.5))
    axs[0].plot(f, s, lw=0.8)
    for d in ensemble_freqs(B_BIAS):
        axs[0].axvline(d, color="gray", lw=0.4)
    axs[0].set_title(f"Ensemble ODMR, B = {B_BIAS.tolist()} mT (8 dips = 4 orientations x 2)")
    axs[0].set_xlabel("microwave frequency (MHz)")
    axs[0].set_ylabel("normalised signal")

    b_earth = np.array([0.03, 0.02, 0.04])  # ~54 uT, Earth-field scale
    fe = np.linspace(2860, 2880, 2000)
    axs[1].plot(fe, odmr_spectrum(fe, b_earth, FWHM, CONTRAST))
    axs[1].set_title(f"Earth-field scale ({np.linalg.norm(b_earth) * 1000:.0f} uT): dips merge (FWHM {FWHM} MHz)")
    axs[1].set_xlabel("microwave frequency (MHz)")
    axs[1].set_ylabel("normalised signal")
    fig.tight_layout()
    fig.savefig(out / "odmr_spectra.png", dpi=120, bbox_inches="tight")
    plt.close(fig)
    spread = float(np.ptp(ensemble_freqs(b_earth)))
    return {"earth_field_uT": round(float(np.linalg.norm(b_earth)) * 1000, 1),
            "earth_dip_spread_MHz": round(spread, 2),
            "earth_expected_shift_MHz_per_axis_max": round(float(GAMMA_MHZ_PER_MT * np.linalg.norm(b_earth)), 2)}


def fig_recovery(out: Path) -> dict:
    f = np.linspace(2700, 3050, 3500)
    signal = np.array([0.05, -0.03, 0.02])         # the small field we want to measure (mT)
    truth = B_BIAS + signal
    noises = [0.0005, 0.001, 0.002, 0.005, 0.01]   # noise per point, fraction of baseline
    med, p90 = [], []
    for sigma in noises:
        errs = []
        for seed in range(20):
            rng = np.random.default_rng(100 + seed)
            s = odmr_spectrum(f, truth, FWHM, CONTRAST) + rng.normal(0, sigma, f.size)
            errs.append(np.linalg.norm(fit_field(f, s, B_BIAS, FWHM, CONTRAST) - truth) * 1000)
        med.append(float(np.median(errs)))
        p90.append(float(np.percentile(errs, 90)))
        print(f"noise {sigma:<7} median |error| {med[-1]:6.2f} uT   90th pct {p90[-1]:6.2f} uT")
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.loglog([CONTRAST / n for n in noises], med, "o-", label="median")
    ax.loglog([CONTRAST / n for n in noises], p90, "s--", label="90th percentile")
    ax.set_xlabel("per-point SNR (contrast / noise)")
    ax.set_ylabel("field error |B_fit - B_true| (uT)")
    ax.set_title("Simulated 3-axis recovery with a known bias field")
    ax.legend()
    fig.savefig(out / "recovery_vs_noise.png", dpi=120, bbox_inches="tight")
    plt.close(fig)
    return {"snr": [CONTRAST / n for n in noises], "median_error_uT": med, "p90_error_uT": p90}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    fig_zeeman(out)
    summary = {"assumptions": {"fwhm_MHz": FWHM, "contrast": CONTRAST, "bias_mT": B_BIAS.tolist()}}
    summary["spectra"] = fig_spectra(out)
    summary["recovery"] = fig_recovery(out)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(summary["spectra"])


if __name__ == "__main__":
    main()
