"""Make a log-multipole comparison of paired response and connected theory."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    folder = Path("theory_predictions/output")
    with np.load(folder / "linear_all_pairings_p22.npz") as data:
        rows = data["rows"]
    with np.load(folder / "spherical_primary.npz") as data:
        spherical_primary = data["binned_primary"]
    lo, hi, _flat_primary, _secondary, secondary_sem, _flat_total, _phase, measured, measured_sem = rows.T
    connected_prediction = spherical_primary + rows[:, 3]
    centers = (lo + hi - 1) / 2
    integration_sem = secondary_sem

    fig, axes = plt.subplots(3, 1, figsize=(10, 9.5), sharex=True,
                             constrained_layout=True,
                             height_ratios=[2, 1, 1])
    axes[0].errorbar(centers, measured * 1e8, yerr=measured_sem * 1e8,
                     fmt="o", color="black", capsize=3,
                     label=r"Linear mark: 1000 paired skies, mean $\pm\sigma$")
    axes[0].errorbar(centers, connected_prediction * 1e8,
                     yerr=integration_sem * 1e8, fmt="^-", color="#e87522",
                     capsize=3,
                     label=r"$T_{q,L}/(1+u)^2$ (leading lensing trispectrum)")
    axes[0].set(ylabel=r"Bandpower [$10^{-8}$]",
                title="Linear mark: paired response and connected trispectrum prediction")
    axes[0].legend(fontsize=8)

    difference = measured - connected_prediction
    axes[1].errorbar(centers, difference * 1e8,
                     yerr=measured_sem * 1e8, fmt="o", color="black",
                     capsize=3,
                     label=r"Simulation − connected prediction; simulation $\sigma$")
    axes[1].set(ylabel=r"Difference [$10^{-8}$]")

    relative_difference = 100 * difference / connected_prediction
    relative_sim_sigma = 100 * measured_sem / connected_prediction
    axes[2].errorbar(centers, relative_difference,
                     yerr=relative_sim_sigma, fmt="o", color="black",
                     capsize=3,
                     label=r"Relative residual; simulation $\sigma$")
    axes[2].set(xlabel=r"Output multipole $L$",
                ylabel=r"Relative residual [% of $T_q$]",
                ylim=(-10, 5))

    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(lo[0], hi[-1])
        ax.axhline(0, color="0.5", lw=0.8)
        ax.grid(alpha=0.2, which="both")
    axes[1].legend(fontsize=8)
    axes[2].legend(fontsize=8)
    fig.savefig(folder / "linear_all_pairings_comparison_logx.png", dpi=180)
    plt.close(fig)
    print("Saved linear_all_pairings_comparison_logx.png")


if __name__ == "__main__":
    main()
