"""Plot the two disconnected Wick contributions to the q=delta*s power."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import roots_legendre

from cmb.core import bin_spectrum, correlation_to_cl
from theory_predictions.full_linear import normalization


def wick_spectra(tt, lmin, sigma, output_lmax):
    """Return K times each Wick product projected from angle to output C_L."""
    ell = np.arange(len(tt))
    _, A, _, window = normalization(tt, lmin, sigma)
    passband = (ell >= lmin).astype(float)
    cl_dd = passband * tt
    cl_ds = cl_dd * window
    cl_ss = cl_dd * window**2
    nquad = (2 * (len(tt) - 1) + output_lmax + 2) // 2
    mu, weights = roots_legendre(nquad)
    correlations = np.zeros((3, nquad))
    previous = np.ones(nquad)
    current = mu.copy()
    for L in ell:
        if L == 0:
            poly = previous
        elif L == 1:
            poly = current
        else:
            following = ((2 * L - 1) * mu * current - (L - 1) * previous) / L
            previous, current = current, following
            poly = current
        factor = (2 * L + 1) / (4 * np.pi) * poly
        correlations[0] += cl_dd[L] * factor
        correlations[1] += cl_ds[L] * factor
        correlations[2] += cl_ss[L] * factor
    xi_dd, xi_ds, xi_ss = correlations
    term_dd_ss = correlation_to_cl(xi_dd * xi_ss, mu, weights, output_lmax) / A**2
    term_ds_sd = correlation_to_cl(xi_ds**2, mu, weights, output_lmax) / A**2
    return term_dd_ss, term_ds_sd


def wick_xi_terms(tt, lmin, sigma, output_lmax):
    """Return the two normalized Wick products as functions of separation."""
    ell = np.arange(len(tt))
    _, A, _, window = normalization(tt, lmin, sigma)
    passband = (ell >= lmin).astype(float)
    cls = np.array((passband * tt, passband * tt * window,
                    passband * tt * window**2))
    nquad = (2 * (len(tt) - 1) + output_lmax + 2) // 2
    mu, _ = roots_legendre(nquad)
    correlations = np.zeros((3, nquad))
    previous = np.ones(nquad)
    current = mu.copy()
    for L in ell:
        if L == 0:
            poly = previous
        elif L == 1:
            poly = current
        else:
            following = ((2 * L - 1) * mu * current - (L - 1) * previous) / L
            previous, current = current, following
            poly = current
        factor = (2 * L + 1) / (4 * np.pi) * poly
        correlations += cls[:, L, None] * factor[None, :]
    xi_dd, xi_ds, xi_ss = correlations
    theta_deg = np.rad2deg(np.arccos(mu))
    order = np.argsort(theta_deg)
    terms = np.array((xi_dd * xi_ss, xi_ds**2)) / A**2
    return theta_deg[order], terms[:, order]


def main():
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    output = Path("theory_predictions/output")
    with np.load(output / "theory_input_spectra.npz") as data:
        tt = data["tt"]
    edges = np.asarray(config["bin_edges"])
    terms = wick_spectra(tt, config["temperature_lmin"],
                         np.deg2rad(config["smoothing_degrees"]), int(edges[-1] - 1))
    theta_deg, xi_terms = wick_xi_terms(
        tt, config["temperature_lmin"],
        np.deg2rad(config["smoothing_degrees"]), int(edges[-1] - 1))
    binned = np.array([bin_spectrum(term, edges) for term in terms])
    centers = np.array([
        np.average(np.arange(lo, hi), weights=2 * np.arange(lo, hi) + 1)
        for lo, hi in zip(edges[:-1], edges[1:])
    ])
    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(centers, binned[0] * 1e6, "o-", lw=2,
            label=r"$C_L^{(1)}$: transform of $K\,\xi_{\delta\delta}\xi_{ss}$")
    ax.plot(centers, binned[1] * 1e6, "s-", lw=2,
            label=r"$C_L^{(2)}$: transform of $K\,\xi_{\delta s}\xi_{s\delta}$")
    ax.set(xscale="log", yscale="log", xlabel=r"Output multipole $L$",
           ylabel=r"Wick contribution to $C_L$ [$10^{-6}$]",
           title=r"Disconnected terms in the $q=\delta s$ power spectrum")
    ax.grid(alpha=0.2)
    ax.legend(fontsize=9)
    fig.savefig(output / "q_wick_contributions.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(theta_deg, xi_terms[0] * 1e6, lw=2,
            label=r"$K\,\xi_{\delta\delta}(\theta)\,\xi_{ss}(\theta)$")
    ax.plot(theta_deg, xi_terms[1] * 1e6, lw=2,
            label=r"$K\,\xi_{\delta s}(\theta)\,\xi_{s\delta}(\theta)$")
    ax.set(xscale="log", yscale="log",
           xlabel=r"Angular separation $\theta$ [degrees]",
           ylabel=r"Wick contribution to $\xi_q(\theta)$ [$10^{-6}$]",
           title=r"Real-space Wick terms for $q=\delta s$",
           xlim=(theta_deg[0], 10))
    ax.set_ylim(1e-2, 2e5)
    ax.grid(alpha=0.2)
    ax.legend(fontsize=9)
    fig.savefig(output / "q_wick_xi_theta.png", dpi=180)
    plt.close(fig)
    rows = np.column_stack((edges[:-1], edges[1:], centers, binned.T))
    np.savetxt(
        output / "q_wick_contributions.csv", rows, delimiter=",",
        header="L_min,L_max,L_eff,C_L_dd_ss,C_L_ds_sd",
        comments="",
    )
    np.savetxt(
        output / "q_wick_xi_theta.csv",
        np.column_stack((theta_deg, xi_terms.T)), delimiter=",",
        header="theta_deg,xi_q_dd_ss,xi_q_ds_sd", comments="",
    )
    print("Saved q_wick_contributions.png and q_wick_xi_theta.png")


if __name__ == "__main__":
    main()
