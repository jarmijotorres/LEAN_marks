"""Compare smoothed temperature spectra with and without the input passband."""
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
    uncut = window**2 * tt[ell]
    filtered = np.where(ell >= lmin, uncut, 0.0)
    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(ell, uncut, color="#276699", lw=2.5, label=r"Without lower cutoff ($2\leq\ell\leq3000$)")
    ax.plot(ell, np.where(filtered > 0, filtered, np.nan), color="#df7c24", lw=2, ls="--", label=r"Study passband (zero below $\ell=600$)")
    ax.axvline(lmin, color="0.5", ls=":", lw=1)
    ax.set(xscale="log", yscale="log", xlim=(2, lmax), xlabel=r"Temperature multipole $\ell$",
           ylabel=r"$C_\ell^{ss}$ [$\mu\mathrm{K}^2$]", title=r"Smoothed temperature power, $\sigma_s=2$ arcmin")
    ax.grid(alpha=0.2)
    ax.legend()
    fig.savefig("theory_predictions/output/temperature_ss_filter.png", dpi=180)
    plt.close(fig)
    print("Saved theory_predictions/output/temperature_ss_filter.png")


if __name__ == "__main__":
    main()
