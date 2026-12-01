"""Compare mean lensed spectra on a rank-mapped unlensed null scale."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2


def score(unlensed, lensed):
    n, d = unlensed.shape
    folds = np.array_split(np.random.default_rng(42).permutation(n), 5)
    scores = np.empty(n)
    for idx in folds:
        train = unlensed[np.setdiff1d(np.arange(n), idx)]
        cov = np.cov(train, rowvar=False)
        cov = .9 * cov + .1 * np.diag(np.diag(cov))
        diff = unlensed[idx] - train.mean(axis=0)
        scores[idx] = np.einsum('ni,ni->n', diff, np.linalg.solve(cov, diff.T).T)
    cov = np.cov(unlensed, rowvar=False)
    cov = .9 * cov + .1 * np.diag(np.diag(cov))
    diff = lensed.mean(axis=0) - unlensed.mean(axis=0)
    value = diff @ np.linalg.solve(cov, diff)
    p = (1 + np.count_nonzero(scores >= value)) / (n + 1)
    return scores, p


def individual_scores(unlensed, lensed):
    n = len(unlensed)
    folds = np.array_split(np.random.default_rng(42).permutation(n), 5)
    null = np.empty(n)
    signal = np.empty(n)
    for idx in folds:
        train = unlensed[np.setdiff1d(np.arange(n), idx)]
        cov = np.cov(train, rowvar=False)
        cov = .9 * cov + .1 * np.diag(np.diag(cov))
        for values, out in ((unlensed, null), (lensed, signal)):
            diff = values[idx] - train.mean(axis=0)
            out[idx] = np.einsum('ni,ni->n', diff, np.linalg.solve(cov, diff.T).T)
    return null, signal


def main():
    root = Path(__file__).resolve().parent.parent
    a = np.load(root / 'cmb_1000_diagnostics/ensemble_vectors_1000.npz')
    b = np.load(root / 'cmb_1000_diagnostics/linear_mark_followup_vectors_1000.npz')
    c = np.load(root / 'ensemble_vectors.npz')
    for data in (b, c):
        if not np.array_equal(a['bin_edges'], data['bin_edges']) or not np.array_equal(a['master_seeds'], data['master_seeds']):
            raise ValueError('Seed or bin mismatch')
    cases = [('Linear, 2′', b['unlensed_linear_auto_residual'], b['lensed_linear_auto_residual'], 'forestgreen'),
             ('Nonlinear, 2′', a['unlensed'], a['lensed'], 'darkorange'),
             ('Nonlinear, 5′', c['unlensed'], c['lensed'], 'mediumpurple')]
    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    for label, un, le, color in cases:
        null, p = score(un, le)
        print(f'{label}: empirical p = {p:.4f}')
        ax.axvline(chi2.isf(p, un.shape[1]), color=color, lw=2.5, label=f'{label} mean lensed (empirical p={p:.3f})')
    n, d = cases[0][1].shape
    mapped = chi2.ppf((np.arange(n) + .5) / n, d)
    ax.hist(mapped, bins=np.arange(0, 31, 1), density=True, histtype='step', lw=2, color='navy', label='Each null (rank mapped)')
    x = np.linspace(0, 30, 500)
    ax.plot(x, chi2.pdf(x, d), '--', color='firebrick', lw=2, label=fr'Common $\chi^2_{{{d}}}$ reference')
    ax.axvline(chi2.ppf(.95, d), color='black', ls='--', label='5% null threshold')
    ax.set(xlabel=fr'Common percentile scale mapped to $\chi^2_{{{d}}}$', ylabel='Probability density', title='Mean lensed spectra on a common unlensed null scale')
    ax.legend(fontsize=9)
    fig.savefig(root / 'cmb_1000_diagnostics/mean_vector_common_null_scale.png', dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    n, d = cases[0][1].shape
    mapped_null = chi2.ppf((np.arange(n) + .5) / n, d)
    ax.hist(mapped_null, bins=np.arange(0, 31, 1), density=True,
            histtype='step', lw=2, color='navy', label='Unlensed null (rank mapped)')
    for label, un, le, color in cases:
        null, signal = individual_scores(un, le)
        p = (1 + (null[None, :] >= signal[:, None]).sum(axis=1)) / (len(null) + 1)
        median_p = np.median(p)
        mapped_median = chi2.isf(median_p, d)
        print(f'{label}: median p = {median_p:.4f}; mapped score = {mapped_median:.2f}')
        ax.axvline(mapped_median, color=color, lw=2.5,
                   label=f'{label} median sky (empirical p={median_p:.3f})')
    x = np.linspace(0, 30, 500)
    ax.plot(x, chi2.pdf(x, d), '--', color='firebrick', lw=2,
            label=fr'Common $\chi^2_{{{d}}}$ reference')
    ax.axvline(chi2.ppf(.95, d), color='black', ls='--', label='5% null threshold')
    ax.set(xlabel=fr'Common percentile scale mapped to $\chi^2_{{{d}}}$',
           ylabel='Probability density', title='Median individual lensed sky on a common unlensed null scale')
    ax.legend(fontsize=9)
    fig.savefig(root / 'cmb_1000_diagnostics/median_lensed_common_null_scale.png', dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 6), constrained_layout=True)
    mapped_null = chi2.ppf((np.arange(n) + .5) / n, d)
    bins = np.arange(0, 31, 1)
    ax.hist(mapped_null, bins=bins, density=True, histtype='step',
            lw=2, color='navy', label='Unlensed null (rank mapped)')
    for label, un, le, color in cases:
        null, signal = individual_scores(un, le)
        # Empirical upper-tail ranks, including the finite-sample correction.
        p = (1 + (null[None, :] >= signal[:, None]).sum(axis=1)) / (n + 1)
        mapped = chi2.isf(p, d)
        fraction = np.mean(signal > np.percentile(null, 95))
        print(f'{label}: above 95% null threshold = {fraction:.1%}; median p = {np.median(p):.3f}')
        ax.hist(mapped, bins=bins, density=True, histtype='step', lw=2,
                color=color, label=f'{label}: {fraction:.1%} above null threshold')
    ax.axvline(chi2.ppf(.95, d), color='black', ls='--', label='5% null threshold')
    ax.set(xlabel=fr'Common percentile scale mapped to $\chi^2_{{{d}}}$',
           ylabel='Probability density', title='Individual lensed skies on a common unlensed null scale')
    ax.legend(fontsize=9)
    fig.savefig(root / 'cmb_1000_diagnostics/mean_lensed_common_null_scale.png', dpi=180)
    plt.close(fig)

if __name__ == '__main__':
    main()
