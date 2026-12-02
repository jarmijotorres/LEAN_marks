"""All three O(C_phi) flat-sky pairings with discrete simulation bin weights.

Secondary pairings are integrated in temperature-mode / internal-diagonal
coordinates. Scrambled Sobol replicates quantify numerical integration error.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import time
import sys

import numpy as np
from scipy.stats import qmc
from theory_predictions.linear_mark import input_spectra, primary_response


def normalization(tt, lmin, sigma):
    ell = np.arange(len(tt), dtype=float)
    w = np.exp(-0.5 * ell * (ell + 1) * sigma**2)
    c = tt.copy()
    c[:lmin] = 0
    variance = np.sum((2 * ell + 1) * c) / (4 * np.pi)
    a = np.sum((2 * ell + 1) * c * (1 + w)) / (4 * np.pi)
    # Gaussian full-sky variance of the raw-field scalar A=V+U.
    var_a = 2 * np.sum((2 * ell + 1) * c**2 * (1 + w)**2) / (4 * np.pi)**2
    return variance, a, var_a, w


def secondary_band(lo, hi, tt, pp, lmin, sigma, power, seed):
    """Both secondary pairings, averaged over integer L with weights 2L+1."""
    if power < 10:
        raise ValueError("Use at least 2**10 Sobol samples")
    ell = np.arange(len(tt))
    _, denom, _, window = normalization(tt, lmin, sigma)
    lmax = ell[-1]
    pl = np.arange(len(pp))
    low_diag, high_diag = 1e-3, 2 * lmax
    log_range = np.log(high_diag / low_diag)
    multipoles = np.arange(lo, hi)
    cdf = np.cumsum(2 * multipoles + 1, dtype=float)
    cdf /= cdf[-1]
    sampler = qmc.Sobol(5, scramble=True, seed=seed)
    batch_power = min(power, 16)
    total = 0.0
    for _ in range(2**(power - batch_power)):
        v = sampler.random(2**batch_power)
        r = np.sqrt(lmin**2 + (lmax**2 - lmin**2) * v[:, 0])
        angle = 2 * np.pi * v[:, 1]
        p = low_diag * np.exp(log_range * v[:, 2])
        phi = 2 * np.pi * v[:, 3]
        L = multipoles[np.searchsorted(cdf, v[:, 4])]
        ax, ay = r * np.cos(angle), r * np.sin(angle)
        px, py = p * np.cos(phi), p * np.sin(phi)
        bx, by = L - ax, -ay
        cx, cy = px - ax, py - ay
        dx, dy = -L - cx, -cy
        bn, cn, dn = np.hypot(bx, by), np.hypot(cx, cy), np.hypot(dx, dy)
        valid = (bn >= lmin) & (bn <= lmax) & (cn >= lmin) & (cn <= lmax) & (dn >= lmin) & (dn <= lmax)
        ca, cb, cc, cd = [np.interp(x, ell, tt) for x in (r, bn, cn, dn)]
        w = 0.25 * (np.interp(r, ell, window) + np.interp(bn, ell, window)) * (np.interp(cn, ell, window) + np.interp(dn, ell, window))
        fac = (px * ax + py * ay) * ca + (px * cx + py * cy) * cc
        fbd = -(px * bx + py * by) * cb - (px * dx + py * dy) * cd
        total += np.sum(valid * w * np.interp(p, pl, pp) * fac * fbd * p**2)
    volume = (lmax**2 - lmin**2) * log_range / (8 * np.pi**2)
    return 2 * total / 2**power * volume / denom**2


def phase_diagonal(L, tt, pp, lmin, sigma, nrad=1200, nangle=512):
    """Finite-area flat-sky estimate of surviving phase-invariant contractions.

    Area=4pi. This is a Fourier-phase proxy, not an exact spherical-harmonic
    phase-control calculation. It estimates the size of a finite-mode effect.
    """
    ell = np.arange(len(tt))
    _, denom, _, window = normalization(tt, lmin, sigma)
    dr = (ell[-1] - lmin) / nrad
    r = (lmin + (np.arange(nrad) + 0.5) * dr)[:, None]
    angle = 2 * np.pi * (np.arange(nangle) + 0.5) / nangle
    x, y = r * np.cos(angle), r * np.sin(angle)
    b = np.hypot(L - x, y)
    valid = (b >= lmin) & (b <= ell[-1])
    ca, cb = np.interp(r, ell, tt), np.interp(b, ell, tt)
    w = 0.5 * (np.interp(r, ell, window) + np.interp(b, ell, window))
    f = L * x * ca + L * (L - x) * cb
    p = np.hypot(2 * x - L, 2 * y)
    g = ((2 * x - L) * x + 2 * y**2) * ca - ((2 * x - L) * (L - x) - 2 * y**2) * cb
    trispectrum = np.interp(L, np.arange(len(pp)), pp) * f**2 + np.interp(p, np.arange(len(pp)), pp) * g**2
    integral = np.sum(valid * r * w**2 * trispectrum) * dr / (2 * np.pi * nangle)
    return 2 * integral / (4 * np.pi) / denom**2


def run(args):
    start = time.monotonic()
    config = json.loads(args.config.read_text())
    args.output.mkdir(parents=True, exist_ok=True)
    cache = args.output / "theory_input_spectra.npz"
    if cache.exists():
        with np.load(cache) as z:
            if int(z["lmax"]) != config["lmax"]:
                raise ValueError("Cached spectrum cutoff differs from configuration")
            tt, pp = z["tt"], z["pp"]
    else:
        # Preserve original lmax=3000 CAMB TT setup; extend only internal phi diagonals.
        tt, _ = input_spectra(config["lmax"])
        _, pp = input_spectra(2 * config["lmax"])
        np.savez_compressed(cache, tt=tt, pp=pp, lmax=config["lmax"])
    sigma = np.deg2rad(config["smoothing_degrees"])
    lmin = config["temperature_lmin"]
    variance, denom, var_a, _ = normalization(tt, lmin, sigma)
    with np.load("cmb_1000_diagnostics/linear_mark_followup_vectors_1000.npz") as z:
        if not np.array_equal(z["bin_edges"], config["bin_edges"]):
            raise ValueError("Theory and simulation bin edges differ")
        vectors = z["paired_linear_auto_residual"]
    rows, replicates = [], []
    for lo, hi in zip(config["bin_edges"][:-1], config["bin_edges"][1:]):
        sample = np.linspace(lo, hi - 1, min(hi - lo, args.primary_samples))
        primary_values = [primary_response(L, tt, pp[:len(tt)], lmin, sigma, args.radial, args.angular) for L in sample]
        phase_values = [phase_diagonal(L, tt, pp, lmin, sigma, args.radial, args.angular) for L in sample]
        ell = np.arange(lo, hi)
        weights = 2 * ell + 1
        primary = np.average(np.interp(ell, sample, primary_values), weights=weights)
        phase = np.average(np.interp(ell, sample, phase_values), weights=weights)
        values = [secondary_band(lo, hi, tt, pp, lmin, sigma, args.power, seed) for seed in range(args.replicates)]
        secondary, error = np.mean(values), np.std(values, ddof=1) / np.sqrt(len(values))
        i = len(rows)
        mean, sem = vectors[:, i].mean(), vectors[:, i].std(ddof=1) / np.sqrt(len(vectors))
        rows.append((lo, hi, primary, secondary, error, primary + secondary, phase, mean, sem))
        replicates.append(values)
        print(f"[{lo},{hi}): primary {primary*1e8:.4f}, secondary {secondary*1e8:.4f} ± {error*1e8:.4f}, total {(primary+secondary)*1e8:.4f}, measured {mean*1e8:.4f}", flush=True)
    headers = ("L_min", "L_max_exclusive", "primary", "secondary", "integration_sem", "total", "phase_proxy", "simulation_mean", "simulation_sem")
    tag = f"p{args.power}"
    with (args.output / f"linear_all_pairings_{tag}.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(headers)
        writer.writerows(rows)
    np.savez_compressed(args.output / f"linear_all_pairings_{tag}.npz", rows=np.array(rows), secondary_replicates=replicates, simulation_covariance=np.cov(vectors, rowvar=False) / len(vectors))
    report = {"power": args.power, "replicates": args.replicates, "radial": args.radial,
              "angular": args.angular, "primary_samples": args.primary_samples,
              "temperature_variance": variance, "A_mean": denom, "A_gaussian_variance": var_a,
              "A_gaussian_relative_sd": np.sqrt(var_a) / denom,
              "inverse_A2_gaussian_fractional_shift": 3 * var_a / denom**2,
              "seconds": time.monotonic() - start,
              "config": config, "python": sys.version,
              "numpy": np.__version__,
              "note": "Inverse-A2 shift alone excludes numerator-denominator covariance; phase proxy is not exact spherical phase randomization."}
    (args.output / f"linear_all_pairings_{tag}.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("configs/cmb_marked_log8_1000.json"))
    parser.add_argument("--output", type=Path, default=Path("theory_predictions/output"))
    parser.add_argument("--power", type=int, default=21)
    parser.add_argument("--replicates", type=int, default=8)
    parser.add_argument("--primary-samples", type=int, default=17)
    parser.add_argument("--radial", type=int, default=1200)
    parser.add_argument("--angular", type=int, default=512)
    args = parser.parse_args()
    if args.replicates < 2 or args.power < 10 or min(args.primary_samples, args.radial, args.angular) < 2:
        parser.error("Need at least two replicates, power >=10 and quadrature sizes >=2")
    run(args)
