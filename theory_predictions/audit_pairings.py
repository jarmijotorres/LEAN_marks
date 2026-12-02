"""Audit the two omitted leading-order lensing trispectrum pairings.

Scrambled Sobol integration errors describe integration variability only.
Results are at output-bin centers, not simulation band averages.
"""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from theory_predictions.linear_mark import input_spectra, primary_response


def secondary(L, tt, pp, lmin, sigma, power=20, seed=1):
    ell = np.arange(len(tt))
    var = np.sum((2 * ell[lmin:] + 1) * tt[lmin:]) / (4 * np.pi)
    win = np.exp(-0.5 * ell * (ell + 1) * sigma**2)
    u = np.sum((2 * ell[lmin:] + 1) * tt[lmin:] * win[lmin:]) / (4 * np.pi * var)
    lmax = ell[-1]
    total = 0.0
    sampler = qmc.Sobol(4, scramble=True, seed=seed)
    for _ in range(2**(power - 16)):
        v = sampler.random(2**16)
        radius = np.sqrt(lmin**2 + (lmax**2 - lmin**2) * v[:, [0, 2]])
        angle = 2 * np.pi * v[:, [1, 3]]
        a = np.column_stack((radius[:, 0] * np.cos(angle[:, 0]), radius[:, 0] * np.sin(angle[:, 0])))
        k = np.column_stack((radius[:, 1] * np.cos(angle[:, 1]), radius[:, 1] * np.sin(angle[:, 1])))
        b = np.array([L, 0]) - a
        d = k - np.array([L, 0])
        c = -k
        an, bn, cn, dn = [np.linalg.norm(x, axis=1) for x in (a, b, c, d)]
        good = (bn >= lmin) & (bn <= lmax) & (dn >= lmin) & (dn <= lmax)
        ca, cb, cc, cd = [np.interp(x, ell, tt) for x in (an, bn, cn, dn)]
        weight = 0.25 * (np.interp(an, ell, win) + np.interp(bn, ell, win)) * (np.interp(cn, ell, win) + np.interp(dn, ell, win))
        diagonal = a + c
        norm = np.linalg.norm(diagonal, axis=1)
        f_ac = np.sum(diagonal * a, axis=1) * ca + np.sum(diagonal * c, axis=1) * cc
        f_bd = np.sum(-diagonal * b, axis=1) * cb + np.sum(-diagonal * d, axis=1) * cd
        # Remaining two pairings have equal integrals for symmetric q weights.
        total += np.sum(good * weight * np.interp(norm, np.arange(len(pp)), pp, right=0) * f_ac * f_bd)
    volume = ((lmax**2 - lmin**2) / (4 * np.pi))**2
    return 2 * total / 2**power * volume / var**2 / (1 + u)**2


if __name__ == "__main__":
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    # Internal diagonals run to twice the temperature cutoff.
    full_tt, pp = input_spectra(2 * config["lmax"])
    tt = full_tt[:config["lmax"] + 1]
    sigma = np.deg2rad(config["smoothing_degrees"])
    rows = []
    for lo, hi in zip(config["bin_edges"][:-1], config["bin_edges"][1:]):
        L = (lo + hi - 1) / 2
        primary = primary_response(L, tt, pp[:len(tt)], config["temperature_lmin"], sigma, 1200, 512)
        values = [secondary(L, tt, pp, config["temperature_lmin"], sigma, seed=j) for j in range(4)]
        mean, error = np.mean(values), np.std(values, ddof=1) / 2
        rows.append((L, primary, mean, error, primary + mean))
        print(f"L={L:g}: primary={primary*1e8:.3f}; secondary={mean*1e8:.3f} ± {error*1e8:.3f}; total={(primary+mean)*1e8:.3f}", flush=True)
    with Path("theory_predictions/output/pairing_audit.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("L_center", "primary", "secondary_sum", "secondary_integration_sem", "total"))
        writer.writerows(rows)
