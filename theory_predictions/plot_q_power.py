"""Plot the full q=delta*s angular power, including Wick and connected parts."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    output = Path("theory_predictions/output")
    rows = np.genfromtxt(output / "linear_power_spectrum_terms.csv",
                         delimiter=",", names=True)
    norms = __import__("json").loads(
        (output / "normalization_audit.json").read_text())["normalizations"]["lensed"]
    unnormalize = (norms["A"] / norms["V"]) ** 2
    lo, hi = rows["L_min"], rows["L_max_exclusive"]
    centers = np.array([
        np.average(np.arange(int(a), int(b)),
                   weights=2 * np.arange(int(a), int(b)) + 1)
        for a, b in zip(lo, hi)
    ])
    # The saved terms are divided by A^2; C_q for dimensionless delta and s
    # is obtained by multiplying by (A/V)^2 = (1+u)^2.
    wick = rows["wick"] * unnormalize
    connected = rows["connected_sum"] * unnormalize
    cq = wick + connected

    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(centers, cq / 1e-6, "o-", lw=2.2,
            label=r"$C_{q,L}=W_L^{qq}+T_{q,L}$")
    ax.set(xscale="log", yscale="log",
           xlabel=r"Output multipole $L$",
           ylabel=r"$C_{q,L}$ [$10^{-6}$]",
           title=r"Full angular power of $q=\delta s-\langle\delta s\rangle$",
           xlim=(lo[0], hi[-1]))
    ax.grid(alpha=0.2, which="both")
    ax.legend(fontsize=10)
    fig.savefig(output / "q_power_spectrum.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(centers, wick / 1e-6, "o-", lw=2,
            label=r"Wick terms $W_L^{qq}$")
    ax.plot(centers, connected / 1e-6, "s-", lw=2,
            label=r"Connected term $T_{q,L}$")
    ax.plot(centers, cq / 1e-6, "^-", lw=2.2,
            label=r"Sum $C_{q,L}=W_L^{qq}+T_{q,L}$")
    ax.set(xscale="log", yscale="log",
           xlabel=r"Output multipole $L$",
           ylabel=r"Angular power [$10^{-6}$]",
           title=r"Wick and connected contributions to $C_{q,L}$",
           xlim=(lo[0], hi[-1]))
    ax.grid(alpha=0.2, which="both")
    ax.legend(fontsize=9)
    fig.savefig(output / "q_power_decomposition.png", dpi=180)
    plt.close(fig)

    values = np.column_stack((lo, hi, centers, wick, connected, cq))
    np.savetxt(output / "q_power_spectrum.csv", values, delimiter=",",
               header="L_min,L_max_exclusive,L_eff,Wick,T_q,C_q", comments="")
    print("Saved q_power_spectrum.png, q_power_decomposition.png, and q_power_spectrum.csv")


if __name__ == "__main__":
    main()
