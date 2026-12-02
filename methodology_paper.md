# Trispectrum contributions to linear and nonlinear marked correlation functions

## Abstract

Marked two-point statistics correlate fields weighted by their local environment and can therefore compress higher-order correlations into a two-point observable. We investigate the connected four-point contribution to the auto-correlations of fields constructed with a linear mark, $m_1(s)=1+s$, and a nonlinear mark, $m_2(s)=(1+s)^2$, where $s$ is a smoothed version of the underlying field. Both marked fields contain a quadratic operator whose auto-correlation includes a projection of the trispectrum. We test this contribution using idealized full-sky CMB temperature simulations: gravitational lensing generates connected four-point structure while the ensemble bispectrum vanishes under the assumed independence of primary temperature and lensing potential. Matched phase controls and an unlensed ensemble provide complementary reference distributions. The completed 1000-pair baseline exhibits a positive mean response for both marks, and the nonlinear statistic has an explicitly measured connected-four-point component. A matched smoothing-scale comparison shows a substantial reduction in amplitude at 5 arcmin. The study addresses the presence and interpretation of trispectrum contributions in marked auto-correlations; its statistical conclusions must distinguish ensemble-mean responses from discrimination of individual skies.

## 1. Introduction and scientific objective

A two-point statistic of a weighted field can depend on higher-order correlations of the original field. This occurs even when the weight is linear: multiplying the field by a linear function of its smoothed environment produces a quadratic term, and correlating that term at two positions introduces four underlying fields. The distinction between a linear and nonlinear *mark* consequently does not determine whether its marked auto-correlation contains a trispectrum contribution.

The central question of this paper is whether the connected four-point term is nonzero relative to an appropriate null, and how it contributes to the measured linear and nonlinear marked auto-correlations. We address this through an operator decomposition, a simulation ensemble with a vanishing bispectrum, and matched two-point controls. The unmarked–marked cross-statistic supplies a complementary cubic-response check.

The CMB lensing experiment is the main numerical demonstration. A periodic three-dimensional field provides a supporting controlled example. The paper compares fixed marks and tests sensitivity to the smoothing scale. Mark optimization, comparison with a standard CMB lensing reconstruction, and claims of additional cosmological information require separate studies.

## 2. Marked observables and their four-point contribution

### 2.1 Field normalization and smoothing

Let $\delta$ denote a mean-zero field and $s$ its smoothed counterpart. For the CMB, filter the temperature map and normalize each realization separately:

$$
\delta=\frac{T_{\rm filtered}-\langle T_{\rm filtered}\rangle}{\sigma_{T_{\rm filtered}}},
\qquad s_{\ell m}=W_\ell \delta_{\ell m},
\qquad W_\ell=\exp\!\left[-\frac12\ell(\ell+1)\sigma_s^2\right].
$$

The contrast $\delta$ is dimensionless and has unit sample variance. It is an analysis variable rather than the physical temperature contrast relative to the mean CMB temperature. The smoothing acts on the temperature contrast used to define the position-dependent mark. The lensing potential enters the remapping, not this smoothing operation.

### 2.2 Linear and nonlinear marked fields

For $p=1,2$, define

$$
m_p(s)=(1+s)^p,\qquad F_p=(1+\delta)(1+s)^p,
\qquad \mu_p=\langle F_p\rangle,
\qquad \delta_{m,p}=F_p/\mu_p-1.
$$

The marked correlation function is

$$
M_p(\theta)=1+\langle \delta_{m,p}(\hat n_1)\delta_{m,p}(\hat n_2)\rangle,
\qquad \hat n_1\cdot\hat n_2=\cos\theta.
$$

We measure its harmonic counterpart, $C_L^{\delta_{m,p}\delta_{m,p}}$. Here $\ell$ labels input temperature modes and $L$ labels output modes of the product fields. For CMB temperature, the factor $1+\delta$ is an algebraic analogue of density weighting. The observable is a mean-normalized weighted-field auto-correlation; no division by the unmarked correlation is applied.

For the linear mark, writing $u=\langle\delta s\rangle$ and taking $\langle\delta\rangle=\langle s\rangle=0$ gives

$$
F_1=1+\delta+s+\delta s,\qquad
\delta_{m,1}=\frac{\delta+s+q}{1+u},\qquad q=\delta s-u.
$$

Thus the linear-mark auto-correlation already includes $\langle q_1q_2\rangle$. The nonlinear mark adds further operators:

$$
F_2=1+\delta+2s+2\delta s+s^2+\delta s^2.
$$

Its auto-correlation contains additional four-field contractions and terms involving up to six fields before accounting for the realized normalization. A nonzero full nonlinear marked residual cannot, by itself, be assigned entirely to the trispectrum.

### 2.3 Connected quadratic-field projection

The centered quadratic field isolates a specific four-point contraction:

$$
\xi_{qq}(\theta)=\xi_{\delta\delta}(\theta)\xi_{ss}(\theta)
+\xi_{\delta s}(\theta)\xi_{s\delta}(\theta)+T_q(\theta),
$$

where

$$
T_q(\theta)=\langle \delta_1s_1\delta_2s_2\rangle_c.
$$

Centering removes the same-position product $u^2$. The two remaining disconnected contractions form the Wick contribution,

$$
W^{qq}(\theta)=\xi_{\delta\delta}(\theta)\xi_{ss}(\theta)
+\xi_{\delta s}(\theta)\xi_{s\delta}(\theta).
$$

We calculate the connected projection as $T_q=\xi_{qq}-W^{qq}$ and transform it consistently to harmonic space:

$$
T_{q,L}=2\pi\int_{-1}^{1}d\mu\,P_L(\mu)T_q(\arccos\mu).
$$

This is a smoothing-weighted projection of the four-point function. Realization-dependent variance and mark normalization must be retained when interpreting the estimator relative to its null.

### 2.4 Sign pairing and normalization coefficients

For each map, construct both sign partners,

$$
F_{p,\pm}=(1\pm\delta)(1\pm s)^p,\qquad
\delta_{m,p,\pm}=F_{p,\pm}/\mu_{p,\pm}-1,
\qquad \mu_{p,\pm}=\langle F_{p,\pm}\rangle,
$$

and average their auto-spectra:

$$
C_{p,L}^{\rm mark}=\frac12\left(C_L^{\delta_{m,p,+}\delta_{m,p,+}}+
C_L^{\delta_{m,p,-}\delta_{m,p,-}}\right).
$$

Sign pairing makes the measured statistic invariant under reversal of the input field. Each partner uses its own realized mean and is part of the same measurement, rather than an independent realization. Expansions of the normalized estimator must include those means.

The explicit $q$ auto-term has coefficient

$$
K_{p,q}=\frac{p^2}{2}\left(\mu_{p,+}^{-2}+\mu_{p,-}^{-2}\right).
$$

For $p=1$, the zero-mean field gives $\mu_{1,+}=\mu_{1,-}=1+u$, hence $K_{1,q}=(1+u)^{-2}$. For $p=2$, $K_{2,q}=2(\mu_{2,+}^{-2}+\mu_{2,-}^{-2})$. Evaluate the contribution $K_{p,q}T_{q,L}$ separately for every map and control before forming residuals. These coefficients follow from the operator expansion and are not fitted amplitudes.

### 2.5 Cubic cross-statistic

The unmarked–linear-mark cross-spectrum contains a cubic term proportional to $C_L^{\delta q}/(1+u)$ after its two-point terms are removed. Its ensemble mean tests the bispectrum projection accessible to this filter. We measure this term without sign pairing, because sign averaging would cancel the odd statistic by construction. The linear-mark auto-spectrum and this cross-spectrum therefore probe different orders of the underlying correlations.

### 2.6 Marked correlation function trispectrum

The following derivation connects the lensed temperature to the connected four-point component of the linear and nonlinear marked auto-spectra. Draw a Gaussian primary temperature $T$ independently of the lensing potential $\phi$. Schematically, the remapped temperature is

$$
\widetilde T(\hat n)=T(\hat n+\nabla\phi(\hat n)).
$$

The spherical remapping is performed numerically. Filter and normalize each lensed or unlensed map separately to obtain $\delta$, as in Section 2.1, then apply the linear smoothing window to obtain $s$. In this section $T_q$ denotes a connected four-point projection and is distinct from the temperature $T$.

#### Linear mark: $p=1$

The linear mark gives the simplest example. With $u=\langle\delta s\rangle$ and $q=\delta s-u$, the weighted field and its normalized contrast are

$$
F_1=(1+\delta)(1+s)=1+\delta+s+\delta s,
\qquad
\delta_{m,1}=\frac{\delta+s+q}{1+u}.
$$

Both $\delta$ and $s$ change sign when the input field is reversed, while $q$ and $u$ do not. The two sign partners therefore have the same mean $1+u$ and satisfy

$$
\delta_{m,1,\pm}=\frac{q\pm(\delta+s)}{1+u}.
$$

Averaging their auto-correlations cancels the cross terms between $q$ and $\delta+s$. The resulting angular correlation is exactly

$$
M_1(\theta)-1
=\frac{\xi_{\delta\delta}+\xi_{\delta s}+\xi_{s\delta}+\xi_{ss}+\xi_{qq}}{(1+u)^2},
$$

where each correlation on the right is evaluated at $\theta$. Equivalently, for output multipole $L$,

$$
C_{1,L}^{\rm mark}
=\frac{C_L^{\delta\delta}+2C_L^{\delta s}+C_L^{ss}+C_L^{qq}}{(1+u)^2}.
$$

Although the mark itself is linear in $s$, density-style weighting introduces the quadratic field $q$. Its correlation contains four factors of the original field. Using the Wick decomposition from Section 2.3,

$$
\xi_{qq}=\underbrace{\xi_{\delta\delta}\xi_{ss}
+\xi_{\delta s}\xi_{s\delta}}_{W^{qq}}
+\underbrace{\langle\delta_1s_1\delta_2s_2\rangle_c}_{T_q}.
$$

Thus the explicit connected four-point contribution to the linear marked spectrum is exactly $K_{1,q}T_{q,L}$, where $K_{1,q}=(1+u)^{-2}$. The full $q$ spectrum also contains $W_L^{qq}$, which is generally nonzero even for a Gaussian field. The coefficient must be evaluated for each map or control before forming residuals; a full linear-mark residual should not automatically be equated with this connected term.

#### Nonlinear mark: $p=2$

For $p=2$, the exact expansion of the weighted field is

$$
F_2=(1+\delta)(1+s)^2
=1+\delta+2s+2\delta s+s^2+\delta s^2.
$$

The normalized marked correlation is $M_2(\theta)=1+\langle \delta_{m,2,1}\delta_{m,2,2}\rangle$. Its two factors contain products of up to six underlying fields before accounting for the realized normalization. For the sign-paired measurement, write

$$
F_{2,\pm}=1+Y\pm X,\qquad
X=\delta+2s+\delta s^2,\qquad Y=2\delta s+s^2.
$$

With $X_c=X-\langle X\rangle$, $Y_c=Y-\langle Y\rangle$, and $\mu_\pm=\langle F_{2,\pm}\rangle$, each normalized sign partner is exactly

$$
\delta_{m,2,\pm}=\frac{Y_c\pm X_c}{\mu_\pm}.
$$

Consequently, its sign-averaged spectrum is

$$
C_{2,L}^{\rm mark}
=A(C_L^{X_cX_c}+C_L^{Y_cY_c})+B C_L^{X_cY_c},
\quad
A=\frac12(\mu_+^{-2}+\mu_-^{-2}),\quad
B=\mu_+^{-2}-\mu_-^{-2}.
$$

The separate realized normalizations are retained, so the cross-term need not vanish for an individual map. Define

$$
q=\delta s-\langle\delta s\rangle,\qquad
r=s^2-\langle s^2\rangle.
$$

Then $Y_c=2q+r$ and $C_L^{Y_cY_c}=4C_L^{qq}+4C_L^{qr}+C_L^{rr}$. Thus the spectrum contains $K_{2,q}C_L^{qq}$, with the exact coefficient $K_{2,q}=4A=2(\mu_+^{-2}+\mu_-^{-2})$, alongside the remaining terms.

To see the four-point content of $C_L^{qq}$, consider two positions. For mean-zero fields, the moment–cumulant decomposition gives

$$
\begin{aligned}
\langle\delta_1s_1\delta_2s_2\rangle={}&
\langle\delta_1s_1\rangle\langle\delta_2s_2\rangle
+\langle\delta_1\delta_2\rangle\langle s_1s_2\rangle\\
&+\langle\delta_1s_2\rangle\langle s_1\delta_2\rangle
+\langle\delta_1s_1\delta_2s_2\rangle_c.
\end{aligned}
$$

The first three products are the disconnected, or Wick, terms. Since $\langle q_1q_2\rangle=\langle\delta_1s_1\delta_2s_2\rangle-\langle\delta s\rangle^2$, centering removes the first product. With $\xi_{\delta s}(\theta)=\langle\delta_1s_2\rangle$, the remaining two products and connected part give the decomposition in Section 2.3. In harmonic space it is

$$
C_L^{qq}=W_L^{qq}+T_{q,L}.
$$

The connected term $T_{q,L}$ is a smoothing-weighted, collapsed projection of the trispectrum, not the full trispectrum. A Gaussian field has a nonzero $C_L^{qq}$ through the Wick terms even though its ensemble connected four-point function vanishes. At finite sample size, the Wick-subtracted estimator fluctuates and must be assessed against the controls and unlensed ensemble.

For a statistic $S$, let $R_i^a[S]$ be its map-minus-mean-phase-control residual for map class $a$, and let $D_i[S]=R_i^{\rm len}[S]-R_i^{\rm unlen}[S]$, as defined in Section 3.3. Evaluate $K_{2,q}T_{q,L}$ separately for every map and control before forming the residual. The measured decomposition is the exact bookkeeping identity

$$
D_i[C_{2,L}^{\rm mark}]
=D_i[K_{2,q}T_{q,L}]
+D_i[C_{2,L}^{\rm mark}-K_{2,q}T_{q,L}].
$$

The remainder contains the disconnected $q$ contribution and the other operator and normalization terms; it cannot in general be assigned to one correlation order. A nonzero full response alone does not isolate the connected $q$ contribution.

## 3. Controlled CMB lensing experiment

### 3.1 Simulation model and bispectrum symmetry

Generate a zero-mean Gaussian primary temperature field $T$ and an independent Gaussian lensing potential $\phi$ from fiducial CAMB spectra, with $C_\ell^{T\phi}=0$. Use lenspyx to remap the primary temperature on the sphere. Each lensed map and its unlensed counterpart share the same primary realization. The simulations are full sky and noiseless.

For fixed $\phi$, lensing is linear in $T$, so reversing $T$ reverses its lensed counterpart $\widetilde T$. The ensemble consequently satisfies

$$
\langle\widetilde T_1\widetilde T_2\widetilde T_3\rangle=0.
$$

Lensing nevertheless generates a connected four-point function. If $C_{ij}(\phi)=\langle\widetilde T_i\widetilde T_j\mid\phi\rangle$, conditional Gaussianity gives

$$
\begin{aligned}
\langle\widetilde T_1\widetilde T_2\widetilde T_3\widetilde T_4\rangle_c={}&
\operatorname{Cov}_\phi[C_{12},C_{34}]
+\operatorname{Cov}_\phi[C_{13},C_{24}]
+\operatorname{Cov}_\phi[C_{14},C_{23}].
\end{aligned}
$$

These covariance terms provide the controlled trispectrum source. The symmetry argument assumes independence of $T$ and $\phi$; correlated temperature components or foregrounds can alter it.

### 3.2 Baseline configuration

The completed baseline comprises 1000 independent paired realizations with the following settings.

| Quantity | Baseline choice |
| --- | --- |
| HEALPix resolution | $N_{\rm side}=2048$ |
| Temperature input passband | $600\le\ell\le3000$ |
| Gaussian mark smoothing | $\sigma_s=2'$; FWHM $4.71'$ |
| Marks | $p=1$ and $p=2$ |
| Phase controls | Ten per lensed or unlensed map |
| Output-bin edges | $[40,80,120,180,260,380,560,800,1200]$ |
| Geometry and contaminants | Full sky; no instrumental noise, mask, or foregrounds |

The baseline nonlinear configuration is `configs/cmb_marked_log8_1000.json`. The linear-mark follow-up replays the same seeds and controls. Earlier $\ell_{\min}=100$ and low-resolution pilots document development choices and do not define the main ensemble.

### 3.3 Matched phase controls and paired residuals

Lensing changes the temperature power spectrum as well as its higher-order correlations. A raw lensed-minus-unlensed difference therefore does not isolate the connected response. For each map, construct phase-randomized controls preserving its harmonic amplitudes and real-field conditions. Verify their measured temperature power matches that of the parent map.

For a statistic $S$ and map class $a\in\{\mathrm{len},\mathrm{unlen}\}$, define

$$
R_i^a[S]=S_i^a-\frac1{N_c}\sum_{j=1}^{N_c}S_{ij}^{a,\mathrm{phase}},
\qquad D_i[S]=R_i^{\mathrm{len}}[S]-R_i^{\mathrm{unlen}}[S],
\qquad N_c=10.
$$

Apply this sequence to the full marked spectrum and to $K_{p,q}T_{q,L}$. The remainder is their difference. Phase controls condition on realized mode amplitudes and supply a matched-spectrum reference; finite phase surrogates need not be exactly Gaussian. The independent unlensed ensemble supplies an additional empirical null after identical filtering, normalization, and control subtraction.

## 4. Null hypotheses and statistical inference

### 4.1 Connected-term and marked-response tests

The primary mechanism test asks whether the ensemble connected-$q$ response differs from its reference value under the matched controls and the unlensed ensemble. Report the signed means of $D[K_{p,q}T_q]$ and $D[C_p^{\rm mark}]$, their uncertainties, and their scale dependence. A nonzero marked response together with a measured connected component supports trispectrum sensitivity; the nonlinear remainder requires separate attribution.

Independent simulation seeds are the units of replication. Estimate the covariance across seeds, including the fluctuations introduced by the finite set of controls. For a vector $D_i$, the mean and its estimated covariance are

$$
\overline D=\frac1N\sum_iD_i,\qquad
\widehat{\operatorname{Cov}}(\overline D)
=\frac1{N(N-1)}\sum_i(D_i-\overline D)(D_i-\overline D)^{\mathsf T}.
$$

Use a joint covariance when combining output bins. Present the uncertainty on the isolated connected contribution as well as on the full marked response. The cubic cross-statistic provides a separate check that the simulated ensemble is consistent with its intended bispectrum symmetry on accessible scales.

### 4.2 Individual-sky null discrimination

A distinct question is whether a single lensed residual vector is unusual under the distribution of unlensed residuals. The current exploratory analysis uses an unlensed covariance with 10% shrinkage toward its diagonal and five-fold scoring of held-out null skies. Report the empirical threshold and the fraction of lensed skies above it for each mark.

A score for the mean lensed vector evaluated against an individual-sky null distribution describes the location of a representative signal relative to that distribution. It is not the significance of the ensemble mean. Final calibrated tail claims require independent null calibration or a consistently held-out procedure for all scored vectors.

## 5. Results from the completed baseline

### 5.1 Responses of both marked auto-spectra

Both marks have positive mean paired residuals in all eight output bins. The values below are in units of $10^{-8}$; they summarize measured amplitudes and must be accompanied by covariance-based uncertainties in the final presentation.

| Output bin $[L_{\min},L_{\max})$ | Linear mark | Nonlinear mark | Nonlinear connected-$q$ component |
| --- | ---: | ---: | ---: |
| $[40,80)$ | 9.376 | 22.233 | 11.017 |
| $[80,120)$ | 7.150 | 17.039 | 8.401 |
| $[120,180)$ | 5.413 | 13.054 | 6.360 |
| $[180,260)$ | 4.156 | 10.206 | 4.883 |
| $[260,380)$ | 3.197 | 8.083 | 3.757 |
| $[380,560)$ | 1.793 | 4.996 | 2.107 |
| $[560,800)$ | 0.842 | 2.405 | 0.989 |
| $[800,1200)$ | 0.038 | 3.014 | 0.044 |

The linear response is consistent with its quadratic $\delta s$ operator. The nonlinear connected-$q$ projection supplies an explicit four-point contribution, while the remainder contains other contractions and potentially higher even orders. A numerical isolation and uncertainty assessment of the linear connected term should accompany its operator-level interpretation before assigning the entire linear residual to that term.

The comparison is in [the marked-spectrum figure](cmb_1000_diagnostics/marked_1000_comparison.png). The matched vectors are stored in `cmb_1000_diagnostics/ensemble_vectors_1000.npz` and `cmb_1000_diagnostics/linear_mark_followup_vectors_1000.npz`, with identical ordered seeds and output bins.

### 5.2 Cubic response and empirical null comparison

For the baseline temperature passband, the unpaired cubic cross-term has lensed and unlensed ensemble means consistent with zero within estimated standard errors in the two bins reaching $L\ge600$. The first of these, $[560,800)$, straddles the temperature cutoff. Lower output bins are strongly suppressed by the input filter on the unmarked leg and do not independently validate a zero bispectrum. A separate ten-pair pilot using the broader temperature range $2\le\ell<1000$ also finds the paired lensed-minus-unlensed cubic term consistent with zero within estimated standard errors. This is a preliminary check of the accessible cubic projection, rather than proof that every bispectrum configuration vanishes; its uncertainty is based on only ten independent pairs.

At the empirical 95th percentile of the unlensed scores, 799 of 1000 linear-mark lensed skies and 883 of 1000 nonlinear-mark lensed skies exceed their respective thresholds. These are exploratory discrimination fractions estimated from finite simulations.

For the matched 5-arcmin nonlinear run, 197 of 1000 lensed skies exceed the corresponding 95th-percentile unlensed threshold. The three individual-sky score distributions are shown on a common empirical null-rank scale in [the individual-sky comparison](cmb_1000_diagnostics/mean_lensed_common_null_scale.png). Each uses its own five-fold unlensed covariance fit with 10% diagonal shrinkage. The matched null distributions coincide on this display by construction.

The median empirical upper-tail rank across individual lensed skies is approximately $p=0.007$ for the linear mark at $2'$ smoothing, $p=0.002$ for the nonlinear mark at $2'$, and $p=0.223$ for the nonlinear mark at $5'$. These summarize the median of individual-sky ranks against each configuration's held-out unlensed scores; they are not significances of an ensemble mean. The [median-sky figure](cmb_1000_diagnostics/median_lensed_common_null_scale.png) maps these ranks to a common scale. The common null display coincides by construction under this rank mapping. The finite simulation sample and shared fold fits make these exploratory empirical tail estimates.

## 6. Smoothing robustness and numerical validation

### 6.1 Matched smoothing-scale experiment

The baseline $2'$ Gaussian sigma corresponds to FWHM $4.71'$, compared with approximately $1.72'$ pixels at $N_{\rm side}=2048$. To test dependence on the local smoothing window, the nonlinear mark is being rerun with $\sigma_s=5'$ (FWHM $11.77'$). The new configuration, `configs/cmb_marked_log8_1000_sigma5.json`, keeps the 1000-seed sequence, temperature passband, ten phase controls, mark exponent, and output bins matched to the baseline. The 5-arcmin vectors contain 1000 pairs with the same ordered seeds and bin edges as the baseline.

The 5-arcmin mean paired nonlinear bandpowers are $(6.600,4.670,3.470,2.671,2.055,1.007,0.159,0.107)\times10^{-8}$, with seed-based standard errors $(0.193,0.142,0.090,0.059,0.031,0.016,0.028,0.010)\times10^{-8}$. The connected-$q$ means are $(4.524,3.238,2.410,1.854,1.432,0.692,0.210,-0.157)\times10^{-8}$, with standard errors $(0.116,0.086,0.055,0.037,0.019,0.010,0.006,0.003)\times10^{-8}$. The matched 5-minus-2-arcmin connected-$q$ differences are $(-6.492,-5.163,-3.951,-3.029,-2.324,-1.415,-0.779,-0.201)\times10^{-8}$, with paired standard errors $(0.042,0.031,0.018,0.011,0.007,0.004,0.002,0.001)\times10^{-8}$. The connected projection therefore changes substantially in amplitude; these results do not support invariance across the two smoothing widths.

For the exploratory five-fold unlensed-null test, 197 of 1000 lensed skies exceed the empirical 95th percentile of the unlensed scores (threshold 14.57; median lensed empirical $p=0.223$). This is a single-sky discrimination test, not a significance for the connected-$q$ ensemble mean. See [the null test](cmb_5arcmin_diagnostics/unlensed_covariance_null_test.png) and [the residual comparison](cmb_5arcmin_diagnostics/marked_null_tests.png). The supplied aggregate vectors contain paired connected-$q$ values but no separate lensed and unlensed connected-$q$ vectors, so an individual-sky connected-$q$ null test cannot be recovered from this file.

Compare the connected-$q$ and full nonlinear responses using per-seed differences between smoothing choices and their covariance. Report changes in amplitude and scale dependence, rather than assuming invariance. The purpose is to establish how strongly the four-point contribution depends on broadening the position-dependent window. This comparison does not include a new linear-mark run unless a corresponding follow-up is performed.

### 6.2 Harmonic, angular, and resolution checks

The ensemble results are currently reported as marked power spectra. Angular correlations require the same multipole cuts and exact Legendre weights for all terms:

$$
M_p(\theta)-1=\sum_L\frac{2L+1}{4\pi}C_{p,L}^{\rm mark}P_L(\cos\theta).
$$

A finite output range defines a band-limited correlation. Quadratic and cubic products of temperature modes through $\ell=3000$ can populate output modes near 6000 and 9000, respectively. Broadening the smoothing window does not replace a check of pixel resolution and harmonic truncation.

An earlier single-realization angular–harmonic consistency check reproduced the connected residual spectra to $2.7\times10^{-14}$ in absolute spectrum units over $40\le L<3000$. This validates the transform for that calculation. Matched realizations at finer resolution and varied output truncation remain necessary to establish stable scales, especially for small-angle correlations. Archive the transform iterations, pixel-window convention, configuration, and software revision with the measurements.

## 7. Relation to quadratic CMB trispectrum statistics

Hu's [*The Angular Trispectrum of the CMB*](https://arxiv.org/abs/astro-ph/0105117) develops full-sky quadratic statistics whose power spectra compress the temperature four-point function. In particular, Sections IV.A and IV.C describe products of filtered temperature fields and the separation of their spectra into a connected trispectrum projection and a disconnected Gaussian contribution. Our $q=\delta s-\langle\delta s\rangle$ is a member of this broad class: $\delta$ carries the temperature passband, while $s$ applies the additional smoothing window $W_\ell$. The Wick term $W_L^{qq}$ plays the role of the disconnected contribution, and $T_{q,L}$ is the corresponding connected projection.

In flat-sky notation, omitting the removed mean mode, the quadratic field is schematically

$$
q(\mathbf L)=\int\frac{d^2\ell}{(2\pi)^2}\,
\delta(\boldsymbol\ell)\delta(\mathbf L-\boldsymbol\ell)
W_{|\mathbf L-\boldsymbol\ell|}.
$$

Interchanging the two factors gives the equivalent symmetrized pair weight $[W_\ell+W_{|\mathbf L-\boldsymbol\ell|}]/2$. Thus the smoothing window selects a particular weighted combination of temperature-mode pairs and hence a particular trispectrum projection. The $2'$ and $5'$ choices probe different projections; their measured difference is not an invariance test.

The linear mark illustrates a known mechanism rather than a new quadratic construction: density-style weighting makes its marked field quadratic even though the mark is linear. Our contribution is to identify and measure this structure in the normalized marked auto-correlations and their matched-control responses. The nonlinear mark adds other operators and contractions; neither its larger response nor its exploratory discrimination fraction alone establishes additional cosmological information.

Hu also studies a lensing-specific quadratic estimator built from the divergence of a filtered temperature-weighted temperature gradient. His weights are optimized for the lensing response and assumed total temperature power under the approximations stated in that paper. Our scalar $q$ is not automatically that optimized estimator. A comparison of information would require applying a standard lensing reconstruction to the same simulations and measuring its joint covariance with the marked statistics.

Hu's discussion of non-overlapping input-multipole subsets suggests a further consistency test: cross-correlate quadratic fields constructed from disjoint temperature bands. Under ideal full-sky Gaussian assumptions, their disconnected cross-bias vanishes, while lensing can correlate the two fields. This would be an independent check of the connected response, with a sensitivity cost from splitting the modes, and requires new calculations.

Finally, our maps are divided by their realized standard deviations and the marked fields by their realized means. These random normalizations are not automatically included in standard fixed-filter quadratic formulas. They must be retained in any direct analytical or numerical comparison with Hu's estimators.

## 8. Discussion and conclusions

The operator decomposition explains why both linear and nonlinear marked auto-correlations can respond to a trispectrum: density-style weighting introduces $\delta s$ even for a linear mark. The controlled lensing ensemble provides a physical example in which sign symmetry removes the ensemble bispectrum while lensing produces a connected four-point function. The marked residuals and explicit quadratic-field projection connect that mechanism to the measured observables.

The baseline shows nonzero mean marked responses and a measured nonlinear connected-four-point component. The strength of the null rejection for that component must be reported with its own covariance. Larger nonlinear amplitudes and the current exploratory null-discrimination fractions do not establish independent cosmological information. The smoothing comparison shows substantial amplitude dependence; resolution checks remain needed to delimit the robustness of the claimed contribution.

The results apply to the stated full-sky, noiseless model and normalization. Realistic masking, instrumental noise, foregrounds, temperature–potential correlations, and joint comparison with lensing estimators require further treatment.

## Appendix A. Supporting periodic three-dimensional example

For a mean-zero periodic field $\delta$, define $s(\mathbf k)=\exp(-k^2R^2/2)\delta(\mathbf k)$ and use the same $p=1,2$ marked-field definitions. The initial nonlinear demonstration fixes $R=10$ and $p=2$. A sign-symmetric injection is

$$
\delta_A=g+A\left(g^3-3\langle g^2\rangle g\right),
$$

where $g$ is Gaussian, $A=0$ defines the null, and the existing example uses $A=2$. Sign pairing and matched Fourier-amplitude phase controls supply the corresponding symmetry and two-point checks. Distinct seeds, rather than sign partners or phase controls, define independent volumes.

For $q=\delta s-\langle\delta s\rangle$, subtract the Wick products at each separation vector before radial averaging. The current pilot multiplies separately binned correlations, which approximates the bin-averaged Wick term; this must be corrected before a precision connected-term comparison. Existing single-volume plots establish an illustrative mechanism rather than an ensemble detection. Their amplitudes are not directly comparable with the angular CMB observables.
