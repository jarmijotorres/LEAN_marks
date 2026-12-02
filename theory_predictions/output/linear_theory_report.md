# Binned linear-mark prediction and audit

All amplitude values below are in units of 1e-8. The mixed-geometry prediction uses an exact spherical primary response plus flat-sky secondary pairings. It is not a full-sky trispectrum prediction. No amplitude was fitted.

| Output bin | Flat total | Spherical primary + flat secondary | Integration SEM | Simulation mean ± SEM |
| --- | ---: | ---: | ---: | ---: |
| [40, 80) | 9.1561 | 9.3307 | 0.0009 | 9.3765 ± 0.1020 |
| [80, 120) | 7.0666 | 7.1492 | 0.0010 | 7.1504 ± 0.0777 |
| [120, 180) | 5.2953 | 5.3370 | 0.0012 | 5.4133 ± 0.0478 |
| [180, 260) | 4.0901 | 4.1117 | 0.0018 | 4.1561 ± 0.0334 |
| [260, 380) | 3.1411 | 3.1515 | 0.0022 | 3.1974 ± 0.0181 |
| [380, 560) | 1.7730 | 1.7765 | 0.0007 | 1.7935 ± 0.0097 |
| [560, 800) | 0.8541 | 0.8550 | 0.0015 | 0.8416 ± 0.0059 |
| [800, 1200) | 0.0414 | 0.0415 | 0.0008 | 0.0376 ± 0.0033 |

## Numerical checks

The secondary integral uses 8 independent scrambled Sobol replicates with 2^22 points each per bin. It samples integer output multipoles with exactly the simulation's 2L+1 weights. The primary integral uses 33 samples per bin, 2400 radial nodes and 1024 angular nodes. The spherical primary evaluates the integer multipoles directly by exact polynomial quadrature.

The changes in secondary bandpowers from the previous Sobol resolution are: -0.0032, -0.0002, -0.0006, 0.0020, 0.0003, 0.0008, 0.0012, 0.0006. Paired-replicate SEMs of those changes are: 0.0026, 0.0018, 0.0024, 0.0021, 0.0010, 0.0010, 0.0009, 0.0012. These are integration checks, not physical model uncertainties.

Tests check temperature-amplitude invariance after normalization, linear scaling with lensing power, zero-lensing behavior, agreement of two independent secondary integration coordinate systems, and a known full-sky Gaunt coefficient for a single temperature shell.

## Normalization and phase controls

In raw filtered-temperature variables, V=<T_f^2>, U=<T_f S>, and A=V+U. The matched linear-mark response is Delta C_qq,raw / A^2. Thus realized temperature-variance normalization and mark-mean normalization combine into one scalar denominator.

Gaussian rms(A)/mean(A) is 0.001335. The isolated second-order shift of E[A^-2] is 5.349e-06. This does not include covariance with the numerator. Replacing the unlensed ensemble denominator by the CAMB lensed one multiplies the prediction by 1.0012973; this resums only a denominator correction, not all higher-order lensing terms.

The first-order numerator/denominator covariance magnitude estimates from Gaussian A variance and measured residual scatter are: 0.0518, 0.0377, 0.0233, 0.0148, 0.0082, 0.0044, 0.0025, 0.0014. They are approximate upper scales for that Taylor term, not measured corrections or rigorous bounds on the non-Gaussian estimator.

The finite-area flat-sky estimate for phase-invariant connected contractions is at most 9.266e-13 in spectrum units. This proxy treats Fourier phases on area 4pi, whereas the simulations randomize spherical-harmonic phases. It therefore estimates the finite-mode scale and is not an exact prediction for the spherical controls. It has not been subtracted from the main plotted curve.

For an unlensed Gaussian ensemble, phase randomization leaves the distribution unchanged, including the matched scalar normalization, so its ensemble-mean residual is exactly zero in the ideal harmonic calculation. Increasing the number of controls reduces noise rather than multiplying the mean response by 1+1/K.

## Remaining scope

The secondary pairings still use the flat-sky approximation, and the lensing trispectrum is truncated at O(C_phi). Realized-normalization covariance and exact spherical phase-control corrections have not been evaluated from the aggregate vectors: those files do not save the per-map A scalars or the harmonic amplitudes needed for that conditioning. Exact empirical corrections require the original per-pair products or a deterministic replay. CAMB's lensed-spectrum denominator is also only a proxy for the finite input-band lenspyx simulations. These limitations should not be interpreted as unexplained order-unity factors.
