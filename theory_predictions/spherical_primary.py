"""Exact full-sky primary response and Wick baseline for fixed normalization.

Gauss-Legendre products evaluate the Gaunt/Wigner-3j sums without explicitly
forming angular-momentum coupling arrays. Lensing is still first order in phi
for the response and O(C_phi) for its spectrum.
"""
from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from cmb.core import correlation_to_cl, bin_spectrum
from theory_predictions.full_linear import normalization


def spectra(tt, pp, lmin, sigma, output_lmax, components=False):
    ell = np.arange(len(tt))
    D = ell * (ell + 1)
    P = (ell >= lmin).astype(float)
    V, A, _, W = normalization(tt, lmin, sigma)
    # Required polynomial degree <= 2*lmax + output_lmax.
    n = (2 * (len(tt) - 1) + output_lmax + 2) // 2
    mu, weights = roots_legendre(n)
    filters = np.array([P, P * W, P * D, P * W * D,
                        P * tt, P * W * tt, P * D * tt, P * W * D * tt,
                        P * W**2 * tt])
    functions = np.zeros((len(filters), n))
    previous = np.ones(n)
    current = mu.copy()
    for l in ell:
        if l == 0:
            poly = previous
        elif l == 1:
            poly = current
        else:
            following = ((2 * l - 1) * mu * current - (l - 1) * previous) / l
            previous, current = current, following
            poly = current
        functions += (filters[:, l] * (2 * l + 1) / (4 * np.pi))[:, None] * poly
    p, pw, pd, pwd, ct, ctw, ctd, ctwd, ctw2 = functions
    zero_deriv = correlation_to_cl(ctw * p + ct * pw, mu, weights, output_lmax)
    derivatives = correlation_to_cl(ctwd * p + ctd * pw - ctw * pd - ct * pwd, mu, weights, output_lmax)
    L = np.arange(output_lmax + 1)
    response = 0.5 * (L * (L + 1) * zero_deriv + derivatives)
    response[0] = 0
    primary = pp[:output_lmax + 1] * (response / A)**2
    wick = correlation_to_cl(ct * ctw2 + ctw**2, mu, weights, output_lmax) / A**2
    # The measured quadratic field is centered separately on each sky.
    wick[0] = 0
    linear = V * (P * tt * (1 + W)**2)[:output_lmax + 1] / A**2
    if components:
        base = V * (P * tt)[:output_lmax + 1] / A**2
        return response, primary, wick + linear, {
            "delta_delta": base,
            "twice_delta_s": 2 * W[:output_lmax + 1] * base,
            "s_s": W[:output_lmax + 1]**2 * base,
            "wick": wick,
        }
    return response, primary, wick + linear


if __name__ == "__main__":
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    with np.load("theory_predictions/output/theory_input_spectra.npz") as z:
        tt, pp = z["tt"], z["pp"]
    edges = np.asarray(config["bin_edges"])
    response, primary, gaussian, terms = spectra(tt, pp, config["temperature_lmin"], np.deg2rad(config["smoothing_degrees"]), edges[-1] - 1, components=True)
    binned = bin_spectrum(primary, edges)
    np.savez_compressed("theory_predictions/output/spherical_primary.npz", raw_response=response, primary=primary,
                        gaussian_mark=gaussian, bin_edges=edges, binned_primary=binned,
                        binned_gaussian_mark=bin_spectrum(gaussian, edges), **terms)
    print("Full-sky primary bins ×1e8:", binned * 1e8)
