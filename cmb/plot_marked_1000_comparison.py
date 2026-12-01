"""Plot matched baseline and 5-arcmin nonlinear marked-spectrum results."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    root = Path(__file__).resolve().parent.parent
    base = np.load(root / 'cmb_1000_diagnostics/ensemble_vectors_1000.npz')
    linear = np.load(root / 'cmb_1000_diagnostics/linear_mark_followup_vectors_1000.npz')
    wide = np.load(root / 'ensemble_vectors.npz')
    for data in (linear, wide):
        if not np.array_equal(base['master_seeds'], data['master_seeds']) or not np.array_equal(base['bin_edges'], data['bin_edges']):
            raise ValueError('Seed or bin mismatch')
    x = base['centers']
    fig, ax = plt.subplots(2, 1, figsize=(12, 9), sharex=True, constrained_layout=True)
    def plot_mean_sem(axis, values, **kwargs):
        axis.errorbar(x, 1e8 * values.mean(0),
                      yerr=1e8 * values.std(0, ddof=1) / np.sqrt(len(values)),
                      marker='o', capsize=3, **kwargs)

    plot_mean_sem(ax[0], linear['paired_linear_auto_residual'],
                  label='Linear, 2′ sigma')
    for data, color, style, label in ((base, 'tab:orange', '-', 'Nonlinear, 2′ sigma'), (wide, 'tab:red', '--', 'Nonlinear, 5′ sigma')):
        plot_mean_sem(ax[0], data['paired_marked'], ls=style, color=color, label=label)
    ax[0].set(title='Paired lensing response: marked auto-spectrum (mean ± SEM)', ylabel=r'$\Delta C_L\;[10^{-8}]$')
    pilot = np.load(root / 'run_cmb_marked_10_2048/linear_mark_followup_unfiltered_vectors.npz')
    edges = pilot['bin_edges']
    selected = edges[1:] <= 1000
    pilot_x = (edges[:-1] + edges[1:]) / 2
    values = (pilot['lensed_ebina_bispectrum'] - pilot['unlensed_ebina_bispectrum'])[:, selected]
    ax[1].errorbar(pilot_x[selected], 1e8 * values.mean(0),
                   yerr=1e8 * values.std(0, ddof=1) / np.sqrt(len(values)),
                   marker='o', ls='none', color='tab:purple', capsize=3,
                   label='Lensed − unlensed, 10 paired skies')
    ax[1].set(title='Bispectrum mark: 2 ≤ ℓ < 1000, 2′ sigma (mean ± SEM)', ylabel=r'$\Delta C_L^{t,q}/\mu\;[10^{-8}]$', xlabel='Marked-field multipole $L$')
    for a in ax:
        a.axhline(0, color='0.5', lw=.8)
        a.grid(alpha=.2)
        a.legend(fontsize=9)
    fig.savefig(root / 'cmb_1000_diagnostics/marked_1000_comparison.png', dpi=180)
    plt.close(fig)

if __name__ == '__main__':
    main()
