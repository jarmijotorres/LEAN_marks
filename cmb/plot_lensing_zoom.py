"""Show matched physical and amplified CMB lensing on a small sky patch."""
from pathlib import Path

import healpy as hp
import matplotlib.pyplot as plt
import numpy as np
from lenspyx import alm2lenmap
from lenspyx.lensing import synfast


def main():
    nside, lmax = 512, 1000
    spectra = np.loadtxt("run_cmb_marked_10_2048/pair_00/input_spectra.csv",
                         delimiter=",", skiprows=1)[:lmax + 1]
    maps, (alms, labels) = synfast(
        {"tt": spectra[:, 1], "pp": spectra[:, 2]}, lmax=lmax,
        geometry=("healpix", {"nside": nside}), seed=12345,
        alm=True, nthreads=4, verbose=False,
    )
    t_alm, phi_alm = alms[labels.index("t")], alms[labels.index("p")]
    primary = hp.alm2map(t_alm, nside, lmax=lmax)
    ell = np.arange(lmax + 1)
    deflection_alm = hp.almxfl(phi_alm, np.sqrt(ell * (ell + 1)))
    amplified = alm2lenmap(t_alm, [5 * deflection_alm],
                           geometry=("healpix", {"nside": nside}),
                           nthreads=4, pol=False)
    lensed = maps["T"]
    out = Path("cmb_example_maps")
    out.mkdir(exist_ok=True)
    limit = 3 * np.std(primary)
    for name, values, title in (
        ("zoom_unlensed", primary, "Unlensed temperature"),
        ("zoom_lensed", lensed, "Lensed temperature: physical deflection"),
        ("zoom_amplified", amplified, "Lensed temperature: 5× deflection (illustration)"),
    ):
        plt.figure(figsize=(7, 7))
        hp.gnomview(values, rot=(0, 0), xsize=600, ysize=600, reso=2,
                    title=title, cmap="bwr", min=-limit, max=limit,
                    unit=r"$\mu$K", hold=True)
        plt.savefig(out / f"{name}.png", dpi=160, bbox_inches="tight")
        plt.close()
    diff = amplified - primary
    diff_limit = np.percentile(np.abs(diff), 99)
    plt.figure(figsize=(7, 7))
    hp.gnomview(diff, rot=(0, 0), xsize=600, ysize=600, reso=2,
                title="5× deflection: lensed minus unlensed", cmap="bwr",
                min=-diff_limit, max=diff_limit, unit=r"$\mu$K", hold=True)
    plt.savefig(out / "zoom_lensing_difference.png", dpi=160, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    main()
