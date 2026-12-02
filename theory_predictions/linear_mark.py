"""Leading flat-sky lensing response of the sign-paired linear mark.

This computes the primary trispectrum pairing only, with ensemble (rather
than realized) normalization. It is not a prediction of the complete
phase-control-subtracted estimator. See the accompanying README.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import camb
import numpy as np


def input_spectra(lmax: int):
    params = camb.CAMBparams()
    params.set_cosmology(H0=67.4, ombh2=0.0224, omch2=0.12, mnu=0.06, tau=0.054)
    params.InitPower.set_params(As=2.1e-9, ns=0.965)
    params.set_for_lmax(lmax, lens_potential_accuracy=1)
    results = camb.get_results(params)
    tt = results.get_cmb_power_spectra(params, CMB_unit="muK", raw_cl=True)["unlensed_scalar"][:lmax + 1, 0]
    pp = results.get_lens_potential_cls(lmax=lmax, raw_cl=True)[:, 0]
    return tt, pp


def primary_response(L, tt, pp, lmin, sigma, nrad, nangle):
    """C_phi(L) times the squared linear response of q to phi(L).

    q uses filtered, unit-ensemble-variance temperature on both legs. The
    lensing response uses the physical unlensed spectrum before the passband.
    A spherical variance is used to match the full-sky normalization; the
    mode-coupling integral itself uses the flat-sky approximation.
    """
    ell = np.arange(len(tt), dtype=float)
    mask = ell >= lmin
    variance = np.sum((2 * ell[mask] + 1) * tt[mask]) / (4 * np.pi)
    window = np.exp(-0.5 * ell * (ell + 1) * sigma**2)
    u = np.sum((2 * ell[mask] + 1) * tt[mask] * window[mask]) / (4 * np.pi * variance)
    # Midpoint integration in radius and angle avoids passband-edge endpoints.
    dr = (ell[-1] - lmin) / nrad
    radii = lmin + (np.arange(nrad) + 0.5) * dr
    angles = (np.arange(nangle) + 0.5) * (2 * np.pi / nangle)
    r = radii[:, None]
    cos = np.cos(angles)[None, :]
    other = np.sqrt(np.maximum(L * L + r * r - 2 * L * r * cos, 0))
    valid = (other >= lmin) & (other <= ell[-1])
    c1 = np.interp(radii, ell, tt)[:, None]
    c2 = np.interp(other, ell, tt, left=0, right=0)
    w1 = np.interp(radii, ell, window)[:, None]
    w2 = np.interp(other, ell, window, left=0, right=0)
    # L·l1 C_l1 + L·l2 C_l2, l2=L-l1. The 1/2 symmetrizes q.
    lens_kernel = L * r * cos * c1 + (L * L - L * r * cos) * c2
    integrand = valid * r * 0.5 * (w1 + w2) * lens_kernel
    response = integrand.sum() * dr * (2 * np.pi / nangle) / (2 * np.pi)**2 / variance
    cphi = np.interp(L, ell, pp)
    return cphi * response**2 / (1 + u)**2


def run(args):
    config = json.loads(args.config.read_text())
    edges = np.asarray(config["bin_edges"], dtype=int)
    tt, pp = input_spectra(config["lmax"])
    sigma = np.deg2rad(config["smoothing_degrees"])
    with np.load(args.vectors) as data:
        if not np.array_equal(data["bin_edges"], edges):
            raise ValueError("Simulation and configuration bin edges differ")
        simulations = data["paired_linear_auto_residual"]
        seeds = data["master_seeds"]
    if len(np.unique(seeds)) != len(seeds) or simulations.shape != (len(seeds), len(edges) - 1):
        raise ValueError("Simulation seeds or vector dimensions are inconsistent")
    if not np.isfinite(simulations).all():
        raise ValueError("Simulation vectors contain non-finite values")
    # Integrate a linearly interpolated, densely sampled theory at each integer L,
    # with the same 2L+1 weights as the simulation pipeline.
    theory = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sample = np.linspace(lo, hi - 1, min(args.samples_per_bin, hi - lo))
        values = np.array([primary_response(L, tt, pp, config["temperature_lmin"], sigma,
                                           args.radial, args.angular) for L in sample])
        multipoles = np.arange(lo, hi)
        theory.append(np.average(np.interp(multipoles, sample, values), weights=2 * multipoles + 1))
    theory = np.asarray(theory)
    mean = simulations.mean(axis=0)
    sem = simulations.std(axis=0, ddof=1) / np.sqrt(len(simulations))
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "linear_primary_comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["L_min", "L_max_exclusive", "primary_flat_sky", "simulation_mean", "simulation_sem"])
        writer.writerows(zip(edges[:-1], edges[1:], theory, mean, sem))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    centers = (edges[:-1] + edges[1:] - 1) / 2
    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.errorbar(centers, mean * 1e8, yerr=sem * 1e8, fmt="o", capsize=3,
                label=f"Paired phase-control response, {len(seeds)} skies (mean ± SEM)")
    ax.plot(centers, theory * 1e8, "s--", label="Leading primary pairing, flat sky")
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set(xlabel="Output multipole $L$", ylabel=r"Bandpower [$10^{-8}$]",
           title="Linear mark: preliminary theory comparison")
    ax.grid(alpha=0.2)
    ax.legend(fontsize=8)
    fig.savefig(args.output / "linear_primary_comparison.png", dpi=180)
    plt.close(fig)
    print("L range         theory       simulation ± SEM  (all × 1e-8)")
    for lo, hi, t, m, s in zip(edges[:-1], edges[1:], theory, mean, sem):
        print(f"[{lo:4d},{hi:4d})  {t*1e8:10.4f}  {m*1e8:10.4f} ± {s*1e8:.4f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("configs/cmb_marked_log8_1000.json"))
    parser.add_argument("--vectors", type=Path, default=Path("cmb_1000_diagnostics/linear_mark_followup_vectors_1000.npz"))
    parser.add_argument("--output", type=Path, default=Path("theory_predictions/output"))
    parser.add_argument("--radial", type=int, default=1200)
    parser.add_argument("--angular", type=int, default=512)
    parser.add_argument("--samples-per-bin", type=int, default=9)
    args = parser.parse_args()
    if min(args.radial, args.angular, args.samples_per_bin) < 2:
        parser.error("quadrature sizes must be at least two")
    run(args)
