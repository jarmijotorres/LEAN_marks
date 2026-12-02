"""Compare CAMB unlensed temperature spectra with and without the passband."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    with np.load("theory_predictions/output/theory_input_spectra.npz") as spectra:
        tt = spectra["tt"]
    low, high = config["temperature_lmin"], config["lmax"]
    if len(tt) <= high:
        raise ValueError("Cached spectrum does not cover the configured passband")
    ell = np.arange(2, high + 1)
    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(ell, tt[ell], color="#276699", lw=2.5, label=r"Without lower cutoff ($2\leq\ell\leq3000$)")
    ax.plot(ell, np.where(ell >= low, tt[ell], np.nan), color="#df7c24", lw=2, ls="--",
            label=r"Study passband (zero below $\ell=600$)")
    ax.axvline(low, color="0.5", ls=":", lw=1)
    ax.set(xlabel=r"Temperature multipole $\ell$", ylabel=r"$C_\ell^{TT}$ [$\mu\mathrm{K}^2$]",
           title="CAMB unlensed temperature power spectrum", xlim=(2, high), xscale="log", yscale="log")
    ax.grid(alpha=0.2)
    ax.legend()
    fig.savefig("theory_predictions/output/temperature_tt_input.png", dpi=180)
    plt.close(fig)
    print("Saved theory_predictions/output/temperature_tt_input.png")


if __name__ == "__main__":
    main()
