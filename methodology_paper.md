# Trispectrum contributions to linear and nonlinear marked correlation functions

## Abstract

Marked two-point statistics correlate fields weighted by their local environment and can therefore compress higher-order correlations into a two-point observable. We investigate the connected four-point contribution to the auto-correlations of fields constructed with a linear mark, $m_1(s)=1+s$, and a nonlinear mark, $m_2(s)=(1+s)^2$, where $s$ is a smoothed version of the underlying field. Both marked fields contain a quadratic operator whose auto-correlation includes a projection of the trispectrum. We test this contribution using idealized full-sky CMB temperature simulations: gravitational lensing generates connected four-point structure while the ensemble bispectrum vanishes under the assumed independence of primary temperature and lensing potential. Matched phase controls and an unlensed ensemble provide complementary reference distributions. The completed 1000-pair baseline exhibits a positive mean response for both marks, and the nonlinear statistic has an explicitly measured connected-four-point component. A matched smoothing-scale comparison shows a substantial reduction in amplitude at 5 arcmin. The study addresses the presence and interpretation of trispectrum contributions in marked auto-correlations; its statistical conclusions must distinguish ensemble-mean responses from discrimination of individual skies.

## 1. Introduction and scientific objective

A two-point statistic of a weighted field can depend on higher-order correlations of the original field. This occurs even when the weight is linear: multiplying the field by a linear function of its smoothed environment produces a quadratic term, and correlating that term at two positions introduces four underlying fields. The distinction between a linear and nonlinear *mark* consequently does not determine whether its marked auto-correlation contains a trispectrum contribution.

The central question of this paper is whether the connected four-point term is nonzero relative to an appropriate null, and how it contributes to the measured linear and nonlinear marked auto-correlations. We address this through an operator decomposition, a simulation ensemble with a vanishing bispectrum, and matched two-point controls. The unmarked–marked cross-statistic supplies a complementary cubic-response check.

The CMB lensing experiment is the main numerical demonstration. A periodic three-dimensional field provides a supporting controlled example. The paper compares fixed marks and tests sensitivity to the smoothing scale. Mark optimization, comparison with a standard CMB lensing reconstruction, and claims of additional cosmological information require separate studies.

## 2. Marked observables and their four-point contribution

### 2.1 Field normalization and smoothing

Let $t$ denote a mean-zero field and $s$ its smoothed counterpart. For the CMB, filter the temperature map and normalize each realization separately:

$$
t=\frac{T_{\rm filtered}-\langle T_{\rm filtered}\rangle}{\sigma_{T_{\rm filtered}}},
\qquad s_{\ell m}=W_\ell t_{\ell m},
\qquad W_\ell=\exp\!\left[-\frac12\ell(\ell+1)\sigma_s^2\right].
$$

The contrast $t$ is dimensionless and has unit sample variance. It is an analysis variable rather than the physical temperature contrast relative to the mean CMB temperature. The smoothing acts on the temperature contrast used to define the position-dependent mark. The lensing potential enters the remapping, not this smoothing operation.

### 2.2 Linear and nonlinear marked fields

For $p=1,2$, define

$$
m_p(s)=(1+s)^p,\qquad F_p=(1+t)(1+s)^p,
\qquad \mu_p=\langle F_p\rangle,
\qquad \delta_m=F_p/\mu_p-1.
$$

The marked correlation function is

$$
M_p(\theta)=1+\langle f_p(\hat n_1)f_p(\hat n_2)\rangle,
\qquad \hat n_1\cdot\hat n_2=\cos\theta.
$$

We measure its harmonic counterpart, $C_L^{f_pf_p}$. Here $\ell$ labels input temperature modes and $L$ labels output modes of the product fields. For CMB temperature, the factor $1+t$ is an algebraic analogue of density weighting. The observable is a mean-normalized weighted-field auto-correlation; no division by the unmarked correlation is applied.

For the linear mark, writing $u=\langle ts\rangle$ and taking $\langle t\rangle=\langle s\rangle=0$ gives

$$
F_1=1+t+s+ts,\qquad
f_1=\frac{t+s+q}{1+u},\qquad q=ts-u.
$$

Thus the linear-mark auto-correlation already includes $\langle q_1q_2\rangle$. The nonlinear mark adds further operators:

$$
F_2=1+t+2s+2ts+s^2+ts^2.
$$

Its auto-correlation contains additional four-field contractions and terms involving up to six fields before accounting for the realized normalization. A nonzero full nonlinear marked residual cannot, by itself, be assigned entirely to the trispectrum.

### 2.3 Connected quadratic-field projection

The centered quadratic field isolates a specific four-point contraction:

$$
\xi_{qq}(\theta)=\xi_{tt}(\theta)\xi_{ss}(\theta)
+\xi_{ts}(\theta)\xi_{st}(\theta)+T_q(\theta),
$$

where

$$
T_q(\theta)=\langle t_1s_1t_2s_2\rangle_c.
$$

Centering removes the same-position product $u^2$. The two remaining disconnected contractions form the Wick contribution,

$$
W^{qq}(\theta)=\xi_{tt}(\theta)\xi_{ss}(\theta)
+\xi_{ts}(\theta)\xi_{st}(\theta).
$$

We calculate the connected projection as $T_q=\xi_{qq}-W^{qq}$ and transform it consistently to harmonic space:

$$
T_{q,L}=2\pi\int_{-1}^{1}d\mu\,P_L(\mu)T_q(\arccos\mu).
$$

This is a smoothing-weighted projection of the four-point function. Realization-dependent variance and mark normalization must be retained when interpreting the estimator relative to its null.

### 2.4 Sign pairing and normalization coefficients

For each map, construct both sign partners,

$$
F_{p,\pm}=(1\pm t)(1\pm s)^p,\qquad
f_{p,\pm}=F_{p,\pm}/\mu_{p,\pm}-1,
\qquad \mu_{p,\pm}=\langle F_{p,\pm}\rangle,
$$

and average their auto-spectra:

$$
C_{p,L}^{\rm mark}=\frac12\left(C_L^{f_{p,+}f_{p,+}}+
C_L^{f_{p,-}f_{p,-}}\right).
$$

Sign pairing makes the measured statistic invariant under reversal of the input field. Each partner uses its own realized mean and is part of the same measurement, rather than an independent realization. Expansions of the normalized estimator must include those means.

The explicit $q$ auto-term has coefficient

$$
K_{p,q}=\frac{p^2}{2}\left(\mu_{p,+}^{-2}+\mu_{p,-}^{-2}\right).
$$

For $p=1$, the zero-mean field gives $\mu_{1,+}=\mu_{1,-}=1+u$, hence $K_{1,q}=(1+u)^{-2}$. For $p=2$, $K_{2,q}=2(\mu_{2,+}^{-2}+\mu_{2,-}^{-2})$. Evaluate the contribution $K_{p,q}T_{q,L}$ separately for every map and control before forming residuals. These coefficients follow from the operator expansion and are not fitted amplitudes.

### 2.5 Cubic cross-statistic

The unmarked–linear-mark cross-spectrum contains a cubic term proportional to $C_L^{tq}/(1+u)$ after its two-point terms are removed. Its ensemble mean tests the bispectrum projection accessible to this filter. We measure this term without sign pairing, because sign averaging would cancel the odd statistic by construction. The linear-mark auto-spectrum and this cross-spectrum therefore probe different orders of the underlying correlations.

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

The linear response is consistent with its quadratic $ts$ operator. The nonlinear connected-$q$ projection supplies an explicit four-point contribution, while the remainder contains other contractions and potentially higher even orders. A numerical isolation and uncertainty assessment of the linear connected term should accompany its operator-level interpretation before assigning the entire linear residual to that term.

The comparison is in [the marked-spectrum figure](cmb_1000_diagnostics/marked_1000_comparison.png). The matched vectors are stored in `cmb_1000_diagnostics/ensemble_vectors_1000.npz` and `cmb_1000_diagnostics/linear_mark_followup_vectors_1000.npz`, with identical ordered seeds and output bins.

### 5.2 Cubic response and empirical null comparison

The unpaired cubic cross-term has lensed and unlensed ensemble means consistent with zero within estimated standard errors in the two bins reaching $L\ge600$. The first of these, $[560,800)$, straddles the temperature cutoff. Lower output bins are strongly suppressed by the input filter on the unmarked leg and do not independently validate a zero bispectrum.

At the empirical 95th percentile of the unlensed scores, 799 of 1000 linear-mark lensed skies and 883 of 1000 nonlinear-mark lensed skies exceed their respective thresholds. These are exploratory discrimination fractions estimated from finite simulations.

For the matched 5-arcmin nonlinear run, 197 of 1000 lensed skies exceed the corresponding 95th-percentile unlensed threshold. The three individual-sky score distributions are shown on a common empirical null-rank scale in [the individual-sky comparison](cmb_1000_diagnostics/mean_lensed_common_null_scale.png). Each uses its own five-fold unlensed covariance fit with 10% diagonal shrinkage. The matched null distributions coincide on this display by construction.

Scoring the mean lensed vector against the individual-sky null gives approximate empirical tails $p\simeq0.078$ and $p\simeq0.031$ for the linear and nonlinear marks, respectively. These values use each mark's own covariance and are not ensemble-mean significances. The mean vector uses the full null covariance fit, whereas null scores are held out, so the comparison is approximate. See [the two-mark null figure](cmb_1000_diagnostics/mean_lensed_null_two_marks.png). The [mean-vector common-rank display](cmb_1000_diagnostics/mean_vector_common_null_scale.png) maps empirical ranks to a common scale; agreement of its null histograms follows from that transformation.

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

## 7. Discussion and conclusions

The operator decomposition explains why both linear and nonlinear marked auto-correlations can respond to a trispectrum: density-style weighting introduces $ts$ even for a linear mark. The controlled lensing ensemble provides a physical example in which sign symmetry removes the ensemble bispectrum while lensing produces a connected four-point function. The marked residuals and explicit quadratic-field projection connect that mechanism to the measured observables.

The baseline shows nonzero mean marked responses and a measured nonlinear connected-four-point component. The strength of the null rejection for that component must be reported with its own covariance. Larger nonlinear amplitudes and the current exploratory null-discrimination fractions do not establish independent cosmological information. The smoothing comparison shows substantial amplitude dependence; resolution checks remain needed to delimit the robustness of the claimed contribution.

The results apply to the stated full-sky, noiseless model and normalization. Realistic masking, instrumental noise, foregrounds, temperature–potential correlations, and joint comparison with lensing estimators require further treatment.

## Appendix A. Supporting periodic three-dimensional example

For a mean-zero periodic field $\delta$, define $s(\mathbf k)=\exp(-k^2R^2/2)\delta(\mathbf k)$ and use the same $p=1,2$ marked-field definitions with $t$ replaced by $\delta$. The initial nonlinear demonstration fixes $R=10$ and $p=2$. A sign-symmetric injection is

$$
\delta_A=g+A\left(g^3-3\langle g^2\rangle g\right),
$$

where $g$ is Gaussian, $A=0$ defines the null, and the existing example uses $A=2$. Sign pairing and matched Fourier-amplitude phase controls supply the corresponding symmetry and two-point checks. Distinct seeds, rather than sign partners or phase controls, define independent volumes.

For $q=\delta s-\langle\delta s\rangle$, subtract the Wick products at each separation vector before radial averaging. The current pilot multiplies separately binned correlations, which approximates the bin-averaged Wick term; this must be corrected before a precision connected-term comparison. Existing single-volume plots establish an illustrative mechanism rather than an ensemble detection. Their amplitudes are not directly comparable with the angular CMB observables.
