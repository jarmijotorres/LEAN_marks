"""Summarize the binned p=1 theory, quadrature convergence and normalization audit."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np


def compare(power):
    folder = Path("theory_predictions/output")
    with np.load(folder / f"linear_all_pairings_p{power}.npz") as z:
        rows, replicates = z["rows"], z["secondary_replicates"]
    with np.load(folder / f"linear_all_pairings_p{power-1}.npz") as z:
        old, old_replicates = z["rows"], z["secondary_replicates"]
    with np.load(folder / "spherical_primary.npz") as z:
        spherical = z["binned_primary"]
    norm = json.loads((folder / "normalization_audit.json").read_text())
    lo, hi, primary, secondary, err, total, phase, measured, sem = rows.T
    hybrid = spherical + secondary
    changes = secondary - old[:, 3]
    change_sem = (replicates - old_replicates).std(axis=1, ddof=1) / np.sqrt(replicates.shape[1])
    correction_factor = norm["lensed_denominator_factor"]
    with (folder / "linear_theory_summary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("L_min", "L_max_exclusive", "primary_flat", "primary_spherical", "secondary_flat", "integration_sem", "flat_total", "spherical_primary_plus_flat_secondary", "hybrid_lensed_denominator", "phase_proxy", "simulation_mean", "simulation_sem", "secondary_resolution_change", "secondary_resolution_change_sem"))
        writer.writerows(zip(lo.astype(int), hi.astype(int), primary, spherical, secondary, err, total, hybrid, hybrid * correction_factor, phase, measured, sem, changes, change_sem))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    centers = (lo + hi - 1) / 2
    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True, constrained_layout=True, height_ratios=[2, 1])
    axes[0].errorbar(centers, measured * 1e8, yerr=sem * 1e8, fmt="o", color="black", capsize=3, label="Linear mark: 1000 paired skies, mean ± SEM")
    axes[0].plot(centers, primary * 1e8, "--", color="0.6", label="Primary pairing only, flat sky")
    axes[0].plot(centers, total * 1e8, "s--", label="All three pairings, flat sky")
    axes[0].errorbar(centers, hybrid * 1e8, yerr=err * 1e8, fmt="^-", capsize=3, label="Spherical primary + flat secondary (integration SEM)")
    axes[0].set(ylabel=r"Bandpower [$10^{-8}$]", title="Linear mark: first-order lensing prediction with fixed ensemble normalization")
    axes[0].legend(fontsize=8)
    axes[1].errorbar(centers, (measured - hybrid) * 1e8, yerr=sem * 1e8, fmt="o", capsize=3, color="black", label="Simulation − mixed-geometry prediction; simulation SEM")
    axes[1].fill_between(centers, -err * 1e8, err * 1e8, alpha=0.25, label="Secondary integration SEM")
    axes[1].set(xlabel="Output multipole $L$", ylabel=r"Difference [$10^{-8}$]")
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.axhline(0, color="0.5", lw=0.8)
        ax.grid(alpha=0.2)
    fig.savefig(folder / "linear_all_pairings_comparison.png", dpi=180)
    plt.close(fig)
    report = ["# Binned linear-mark prediction and audit", "",
              "All amplitude values below are in units of 1e-8. The mixed-geometry prediction uses an exact spherical primary response plus flat-sky secondary pairings. It is not a full-sky trispectrum prediction. No amplitude was fitted.", "",
              "| Output bin | Flat total | Spherical primary + flat secondary | Integration SEM | Simulation mean ± SEM |",
              "| --- | ---: | ---: | ---: | ---: |"]
    for a, b, f, h, e, m, s in zip(lo, hi, total, hybrid, err, measured, sem):
        report.append(f"| [{int(a)}, {int(b)}) | {f*1e8:.4f} | {h*1e8:.4f} | {e*1e8:.4f} | {m*1e8:.4f} ± {s*1e8:.4f} |")
    report.extend(["", "## Numerical checks", "",
                   f"The secondary integral uses 8 independent scrambled Sobol replicates with 2^{power} points each per bin. It samples integer output multipoles with exactly the simulation's 2L+1 weights. The primary integral uses 33 samples per bin, 2400 radial nodes and 1024 angular nodes. The spherical primary evaluates the integer multipoles directly by exact polynomial quadrature.", "",
                   "The changes in secondary bandpowers from the previous Sobol resolution are: " + ", ".join(f"{x*1e8:.4f}" for x in changes) + ". Paired-replicate SEMs of those changes are: " + ", ".join(f"{x*1e8:.4f}" for x in change_sem) + ". These are integration checks, not physical model uncertainties.", "",
                   "Tests check temperature-amplitude invariance after normalization, linear scaling with lensing power, zero-lensing behavior, agreement of two independent secondary integration coordinate systems, and a known full-sky Gaunt coefficient for a single temperature shell.", "",
                   "## Normalization and phase controls", "",
                   "In raw filtered-temperature variables, V=<T_f^2>, U=<T_f S>, and A=V+U. The matched linear-mark response is Delta C_qq,raw / A^2. Thus realized temperature-variance normalization and mark-mean normalization combine into one scalar denominator.", "",
                   f"Gaussian rms(A)/mean(A) is {norm['normalizations']['unlensed']['relative_sd_A_Gaussian']:.6f}. The isolated second-order shift of E[A^-2] is {norm['normalizations']['unlensed']['inverse_A2_only_relative_shift']:.3e}. This does not include covariance with the numerator. Replacing the unlensed ensemble denominator by the CAMB lensed one multiplies the prediction by {correction_factor:.7f}; this resums only a denominator correction, not all higher-order lensing terms.", "",
                   "The first-order numerator/denominator covariance magnitude estimates from Gaussian A variance and measured residual scatter are: " + ", ".join(f"{x*1e8:.4f}" for x in norm['first_order_covariance_magnitude_estimate']) + ". They are approximate upper scales for that Taylor term, not measured corrections or rigorous bounds on the non-Gaussian estimator.", "",
                   f"The finite-area flat-sky estimate for phase-invariant connected contractions is at most {np.max(np.abs(phase)):.3e} in spectrum units. This proxy treats Fourier phases on area 4pi, whereas the simulations randomize spherical-harmonic phases. It therefore estimates the finite-mode scale and is not an exact prediction for the spherical controls. It has not been subtracted from the main plotted curve.", "",
                   "For an unlensed Gaussian ensemble, phase randomization leaves the distribution unchanged, including the matched scalar normalization, so its ensemble-mean residual is exactly zero in the ideal harmonic calculation. Increasing the number of controls reduces noise rather than multiplying the mean response by 1+1/K.", "",
                   "## Remaining scope", "",
                   "The secondary pairings still use the flat-sky approximation, and the lensing trispectrum is truncated at O(C_phi). Realized-normalization covariance and exact spherical phase-control corrections have not been evaluated from the aggregate vectors: those files do not save the per-map A scalars or the harmonic amplitudes needed for that conditioning. Exact empirical corrections require the original per-pair products or a deterministic replay. CAMB's lensed-spectrum denominator is also only a proxy for the finite input-band lenspyx simulations. These limitations should not be interpreted as unexplained order-unity factors."])
    (folder / "linear_theory_report.md").write_text("\n".join(report) + "\n")
    print("Saved linear_theory_summary.csv, linear_all_pairings_comparison.png and linear_theory_report.md")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=22)
    compare(parser.parse_args().power)
