"""Estimate fixed and Gaussian-realized normalization effects for the p=1 mark."""
import json
from pathlib import Path
import camb
import numpy as np
from theory_predictions.full_linear import normalization


def run():
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    params = camb.CAMBparams()
    params.set_cosmology(H0=67.4, ombh2=0.0224, omch2=0.12, mnu=0.06, tau=0.054)
    params.InitPower.set_params(As=2.1e-9, ns=0.965)
    params.set_for_lmax(config["lmax"], lens_potential_accuracy=1)
    spectra = camb.get_results(params).get_cmb_power_spectra(CMB_unit="muK", raw_cl=True)
    sigma = np.deg2rad(config["smoothing_degrees"])
    norms = {}
    for label, name in (("unlensed", "unlensed_scalar"), ("lensed", "lensed_scalar")):
        tt = spectra[name][:config["lmax"] + 1, 0]
        v, a, va, _ = normalization(tt, config["temperature_lmin"], sigma)
        norms[label] = {"V": v, "A": a, "Var_A_Gaussian": va, "relative_sd_A_Gaussian": np.sqrt(va) / a,
                        "inverse_A2_only_relative_shift": 3 * va / a**2}
    factor = (norms["unlensed"]["A"] / norms["lensed"]["A"])**2
    np.savez_compressed("theory_predictions/output/normalization_input_spectra.npz",
                        unlensed_tt=spectra["unlensed_scalar"][:config["lmax"] + 1, 0],
                        lensed_tt=spectra["lensed_scalar"][:config["lmax"] + 1, 0])
    with np.load("cmb_1000_diagnostics/linear_mark_followup_vectors_1000.npz") as z:
        le, un = z["lensed_linear_auto_residual"], z["unlensed_linear_auto_residual"]
        # Leading covariance magnitude estimate, using observed normalized
        # residual scatter and Gaussian rms(A). This is not a rigorous bound
        # on the non-Gaussian estimator or on higher Taylor terms.
        scale = 2 * (le.std(axis=0, ddof=1) * norms["lensed"]["relative_sd_A_Gaussian"]
                     + un.std(axis=0, ddof=1) * norms["unlensed"]["relative_sd_A_Gaussian"])
    report = {"normalizations": norms, "lensed_denominator_factor": factor,
              "first_order_covariance_magnitude_estimate": scale.tolist(),
              "interpretation": "The Gaussian inverse-A2 shift excludes numerator covariance. The covariance magnitude uses a first-order Taylor expansion and Gaussian A variance; it is a scale estimate, not an exact correction. Lensed-denominator replacement resums one higher-order effect only. CAMB lensed spectra do not exactly reproduce the finite-band lenspyx simulations."}
    Path("theory_predictions/output/normalization_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    run()
