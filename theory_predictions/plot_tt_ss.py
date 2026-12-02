"""Plot unsmoothed and smoothed CAMB temperature spectra with matched passbands."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    with np.load("theory_predictions/output/theory_input_spectra.npz") as data:
        tt = data["tt"]
    lmin, lmax = config["temperature_lmin"], config["lmax"]
    ell = np.arange(2, lmax + 1)
    sigma = np.deg2rad(config["smoothing_degrees"])
    window = np.exp(-0.5 * ell * (ell + 1) * sigma**2)
    ss = tt[ell] * window**2
    ts = tt[ell] * window
    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    for values, color, label in ((tt[ell], "#276699", r"$C_\ell^{\delta\delta}$"),
                                 (ts, "#3e8b55", r"$C_\ell^{\delta s}$"),
                                 (ss, "#c96c26", r"$C_\ell^{ss}$")):
        ax.plot(ell, values, color=color, lw=2.5, label=label)
    ax.axvline(lmin, color="0.5", ls=":", lw=1, label=r"$\ell=600$ cutoff")
    ax.set(xscale="log", yscale="log", xlim=(100, lmax), xlabel=r"Temperature multipole $\ell$",
           ylabel=r"Angular power $C_\ell$ [$\mu\mathrm{K}^2$]",
           title=r"Unlensed temperature and smoothed temperature (FWHM = 4.71 arcmin)")
    ax.grid(alpha=0.2)
    ax.legend(fontsize=8)
    fig.savefig("theory_predictions/output/temperature_tt_ss.png", dpi=180)
    plt.close(fig)
    print("Saved theory_predictions/output/temperature_tt_ss.png")


if __name__ == "__main__":
    main()
