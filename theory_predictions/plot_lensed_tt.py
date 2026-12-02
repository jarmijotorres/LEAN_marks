"""Compare CAMB unlensed and lensing-potential-lensed TT spectra."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    output = Path("theory_predictions/output")
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    with np.load(output / "normalization_input_spectra.npz") as data:
        unlensed = data["unlensed_tt"]
        lensed = data["lensed_tt"]

    ell = np.arange(100, min(config["lmax"], len(unlensed) - 1,
                             len(lensed) - 1) + 1)
    residual = (lensed[ell] - unlensed[ell]) / unlensed[ell]
    fig, (ax, residual_ax) = plt.subplots(
        2, 1, figsize=(9, 6.5), sharex=True, constrained_layout=True,
        gridspec_kw={"height_ratios": [3, 1.25]})
    ax.plot(ell, unlensed[ell], color="#d62728", lw=2.5,
            label=r"Unlensed $C_\ell^{TT}$")
    ax.plot(ell, lensed[ell], color="#2ca02c", lw=2.5,
            label=r"Lensed $C_\ell^{TT}$ (lensing potential included)")
    ax.axvline(config["temperature_lmin"], color="0.5", ls=":", lw=1,
               label=rf"Input cutoff $\ell={config['temperature_lmin']}$")
    ax.set(xscale="log", yscale="log", xlim=(100, ell[-1]),
           ylabel=r"Angular power $C_\ell^{TT}$ [$\mu\mathrm{K}^2$]",
           title=r"CMB temperature power with and without lensing")
    ax.grid(alpha=0.2, which="both")
    ax.legend(fontsize=8)
    residual_ax.plot(ell, residual * 100, color="#2ca02c", lw=1.8)
    residual_ax.axhline(0, color="0.4", lw=0.8)
    residual_ax.axvline(config["temperature_lmin"], color="0.5", ls=":", lw=1)
    residual_ax.set(xscale="log", xlabel=r"Temperature multipole $\ell$",
                    ylabel=r"Relative residual [%]",
                    xlim=(100, ell[-1]))
    residual_ax.grid(alpha=0.2, which="both")
    fig.savefig(output / "temperature_tt_lensed_unlensed.png", dpi=180)
    plt.close(fig)

    np.savetxt(output / "temperature_tt_lensed_unlensed.csv",
               np.column_stack((ell, unlensed[ell], lensed[ell], residual)),
               delimiter=",",
               header="ell,unlensed_TT,lensed_TT,(lensed_minus_unlensed)_over_unlensed",
               comments="")
    print("Saved temperature_tt_lensed_unlensed.png and .csv")


if __name__ == "__main__":
    main()
