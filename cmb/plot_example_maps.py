"""Generate a matched lower-resolution example from saved ensemble spectra."""
from pathlib import Path

import healpy as hp
import matplotlib.pyplot as plt
import numpy as np
from lenspyx.lensing import synfast

from cmb.core import phase_randomize_alm


def main():
    nside, lmax = 512, 1000
    spectra = np.loadtxt("run_cmb_marked_10_2048/pair_00/input_spectra.csv",
                         delimiter=",", skiprows=1)[:lmax + 1]
    maps, (alms, labels) = synfast(
        {"tt": spectra[:, 1], "pp": spectra[:, 2]}, lmax=lmax,
        geometry=("healpix", {"nside": nside}), seed=12345,
        alm=True, nthreads=4, verbose=False,
    )
    unlensed = hp.alm2map(alms[labels.index("t")], nside, lmax=lmax)
    lensed = maps["T"]
    lensed_alm = hp.map2alm(lensed, lmax=lmax, iter=3)
    phase = hp.alm2map(phase_randomize_alm(lensed_alm, lmax, 9876),
                       nside, lmax=lmax)
    out = Path("cmb_example_maps")
    out.mkdir(exist_ok=True)
    limit = 3 * np.std(unlensed)
    for name, values, title in (
        ("unlensed_temperature", unlensed, "Unlensed CMB temperature"),
        ("lensed_temperature", lensed, "Lensed CMB temperature"),
        ("phase_randomized_lensed", phase, "Phase-randomized lensed temperature"),
    ):
        plt.figure(figsize=(10, 5.5))
        hp.mollview(values, title=title, cmap="bwr", min=-limit, max=limit,
                    unit=r"$\mu$K", xsize=1600, hold=True)
        plt.savefig(out / f"{name}.png", dpi=180, bbox_inches="tight")
        plt.close()


if __name__ == "__main__":
    main()
