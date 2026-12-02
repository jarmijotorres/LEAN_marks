"""Plot absolute p=1 marked C_L terms separately from the paired-response plot."""
from pathlib import Path
import json
import numpy as np
from cmb.core import bin_spectrum
from theory_predictions.spherical_primary import spectra


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    folder = Path("theory_predictions/output")
    config = json.loads(Path("configs/cmb_marked_log8_1000.json").read_text())
    factor = json.loads((folder / "normalization_audit.json").read_text())["lensed_denominator_factor"]
    with np.load(folder / "spherical_primary.npz") as z:
        edges = z["bin_edges"]
        primary = z["binned_primary"] * factor
    with np.load(folder / "normalization_input_spectra.npz") as z:
        lensed_tt = z["lensed_tt"]
    _, _, _, raw_terms = spectra(lensed_tt, np.zeros(len(lensed_tt)), config["temperature_lmin"],
                                 np.deg2rad(config["smoothing_degrees"]), edges[-1] - 1, components=True)
    terms = {name: bin_spectrum(values, edges) for name, values in raw_terms.items()}
    with np.load(folder / "linear_all_pairings_p22.npz") as z:
        rows = z["rows"]
    if not np.array_equal(rows[:, :2], np.column_stack((edges[:-1], edges[1:]))):
        raise ValueError("Bin edges differ")
    secondary, numerical_sem = rows[:, 3] * factor, rows[:, 4] * factor
    connected = primary + secondary
    gaussian = sum(terms.values())
    total = gaussian + connected
    centers = np.array([np.average(np.arange(lo, hi), weights=2 * np.arange(lo, hi) + 1) for lo, hi in zip(edges[:-1], edges[1:])])
    ordinary = terms["delta_delta"] + terms["twice_delta_s"] + terms["s_s"]
    disconnected = terms["wick"]
    np.testing.assert_allclose(total, ordinary + disconnected + connected, rtol=1e-14, atol=0)
    fig, axes = plt.subplots(2, 1, figsize=(10, 7.5), sharex=True, constrained_layout=True,
                             height_ratios=[3, 1.5])
    baseline = np.zeros_like(total)
    groups = ((ordinary, "#4c78a8", r"A: two-point  $K(C_L^{\delta\delta}+2C_L^{\delta s}+C_L^{ss})$"),
              (disconnected, "#e3a044", r"B: disconnected  $K W_L^{qq}$"),
              (connected, "#9065b0", r"C: connected  $K T_{q,L}$"))
    for values, color, label in groups:
        axes[0].stairs((baseline + values) * 1e6, edges, baseline=baseline * 1e6,
                       fill=True, color=color, alpha=0.8, label=label)
        baseline += values
    axes[0].stairs(total * 1e6, edges, color="black", lw=0.8,
                   label=r"Final marked spectrum: $C_{1,L}^{\rm mark}=A+B+C$")
    axes[0].set(ylabel=r"Angular power $C_L$ [$10^{-6}$]", ylim=(0, total.max() * 1e6 * 1.35),
                title="Linear marked power spectrum: add the three stacked contributions")
    axes[0].legend(fontsize=9, loc="upper left", framealpha=0.95)
    fraction = 100 * connected / total
    axes[1].stairs(fraction, edges, color="#9065b0", lw=2)
    axes[1].set(xlabel="Output multipole $L$", ylabel="Connected share [%]", ylim=(0, fraction.max() * 1.25),
                title="C is already included in the total above; its small fractional contribution is enlarged here")
    for ax in axes:
        ax.grid(alpha=0.15)
        ax.set_xlim(edges[0], edges[-1])
    fig.supxlabel(r"All terms use the same bins and $K=(1+u)^{-2}$; approximate theory, fixed ensemble normalization", fontsize=9)
    fig.savefig(folder / "linear_power_spectrum_terms.png", dpi=180)
    plt.close(fig)
    names = list(terms)
    values = np.column_stack((edges[:-1], edges[1:], *(terms[n] for n in names), primary, secondary, connected, total, ordinary, disconnected, fraction))
    np.savetxt(folder / "linear_power_spectrum_terms.csv", values, delimiter=",", header=",".join(["L_min", "L_max_exclusive", *names, "connected_primary", "connected_secondary", "connected_sum", "sum", "A_two_point", "B_disconnected", "connected_share_percent"]), comments="")
    print("Saved linear_power_spectrum_terms.png and .csv")


if __name__ == "__main__":
    main()
