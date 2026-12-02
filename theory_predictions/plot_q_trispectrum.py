"""Plot the connected lensing-trispectrum contribution for q=delta*s."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    output = Path("theory_predictions/output")
    rows = np.genfromtxt(output / "linear_power_spectrum_terms.csv",
                         delimiter=",", names=True)
    norms = json.loads((output / "normalization_audit.json").read_text())["normalizations"]["lensed"]
    unnormalize = (norms["A"] / norms["V"]) ** 2
    lo, hi = rows["L_min"], rows["L_max_exclusive"]
    centers = np.array([
        np.average(np.arange(int(a), int(b)),
                   weights=2 * np.arange(int(a), int(b)) + 1)
        for a, b in zip(lo, hi)
    ])
    total = rows["connected_sum"] * unnormalize

    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(centers, total / 1e-8, "o-", lw=2.2,
            label=r"$T_{q,L}$ for $q=\delta s-\langle\delta s\rangle$")
    ax.set(xscale="log", yscale="log",
           xlabel=r"Output multipole $L$",
           ylabel=r"Connected contribution $T_{q,L}$ [$10^{-8}$]",
           title=r"Connected angular power of $q=\delta s-\langle\delta s\rangle$",
           xlim=(lo[0], hi[-1]))
    ax.grid(alpha=0.2, which="both")
    ax.legend(fontsize=9)
    fig.savefig(output / "q_trispectrum_contribution.png", dpi=180)
    plt.close(fig)
    print("Saved q_trispectrum_contribution.png")


if __name__ == "__main__":
    main()
