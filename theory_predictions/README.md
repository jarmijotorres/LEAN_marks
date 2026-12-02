# Linear-mark theory predictions

## Current calculation

`full_linear.py` computes all three leading O(C_phi) lensing trispectrum
pairings with the linear-mark coefficient. It averages over the actual
integer output bins with the same 2L+1 weights as the simulations. The
secondary integral samples the internal lensing diagonal logarithmically,
which substantially reduces its numerical error compared with the initial
annulus-annulus audit. Independent scrambled Sobol replicates quantify the
integration uncertainty.

`spherical_primary.py` independently evaluates the primary pairing on the
full sky using exact Gauss-Legendre products equivalent to Gaunt/Wigner-3j
sums. It also saves the fixed-normalization Gaussian marked spectrum, from
the linear two-point terms and the Wick contribution. The secondary terms
remain flat-sky approximations.

`normalization_audit.py` calculates the ensemble denominator, Gaussian
normalization-fluctuation scales, and a CAMB lensed-denominator variant.
`full_linear.py` also calculates a finite-area Fourier-phase proxy for the
control correction; this is not exact spherical phase randomization.

Run from the repository root with the react interpreter and
OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1; set MPLCONFIGDIR=/private/tmp/mpl_theory
when generating the figure:

```bash
python -m theory_predictions.full_linear --power 21 --replicates 8 --primary-samples 33 --radial 2400 --angular 1024
python -m theory_predictions.full_linear --power 22 --replicates 8 --primary-samples 33 --radial 2400 --angular 1024
python -m theory_predictions.spherical_primary
python -m theory_predictions.normalization_audit
python -m theory_predictions.compare_predictions --power 22
python -m unittest theory_predictions.test_linear_mark
```

The current comparison is in `output/linear_all_pairings_comparison.png`,
with values in `output/linear_theory_summary.csv` and the numerical audit and
remaining limitations in `output/linear_theory_report.md`. No amplitude is
fitted. The curve with spherical primary plus flat secondary terms is a
mixed-geometry calculation, not a complete spherical prediction. Raw
temperature inputs and lensing spectra are cached in
`output/theory_input_spectra.npz`; regenerate that cache if the fixed CAMB
cosmology or spectrum-generation code changes.

For an additional absolute-power decomposition, run
`python -m theory_predictions.plot_power_terms` after the commands above.
It saves `output/linear_power_spectrum_terms.png` and the matching CSV. The
top panel stacks three contributions: A (the sum of the ordinary two-point
terms), B (the disconnected Wick term), and C (the connected contribution).
The black boundary is their sum, the predicted marked spectrum. All terms
use the same output bins. The lower panel shows C as a percentage of that
total, since its thin strip is otherwise difficult to see. The Gaussian terms use the CAMB
lensed temperature spectrum and its fixed ensemble normalization. The
connected terms use the original leading-order calculation with the
lensed-denominator correction applied. This is an approximate absolute
lensed spectrum, not the phase-subtracted paired response or a direct
measurement of the raw simulation spectrum. CAMB's lensed spectrum does not
exactly reproduce the finite input-band lenspyx maps.

### Spherical primary and normalization conventions

Use raw filtered temperature $T_f$, its smoothed version $S$, and
$V=\langle T_f^2\rangle$, $U=\langle T_f S\rangle$. Since
$\delta=T_f/\sqrt V$, the quadratic marked part can be written

$$
\frac{q}{1+u}=\frac{T_fS-U}{A},\qquad A=V+U.
$$

For matched harmonic amplitudes A is the same for the map and its phase
controls. This combines the variance and mark-mean normalizations without
introducing a nonlinear-mark coefficient. The exact ensemble target is
$E[\Delta C_{qq,\mathrm{raw}}/A^2]$, not a ratio of ensemble means.

For a fixed ensemble A, the spherical primary contribution is
$C_L^{\phi\phi}(R_L/A)^2$, where

$$
R_L=\frac{1}{2L+1}\sum_{l_1l_2}h_{l_1l_2L}^2
 P_{l_1}P_{l_2}\frac{W_{l_1}+W_{l_2}}{2}\,f_{l_1l_2L},
$$

$$
h_{l_1l_2L}^2=\frac{(2l_1+1)(2l_2+1)(2L+1)}{4\pi}
\begin{pmatrix}l_1&l_2&L\\0&0&0\end{pmatrix}^2,
$$

$$
f_{l_1l_2L}=\tfrac12[L(L+1)+l_1(l_1+1)-l_2(l_2+1)]C_{l_1}^{TT}
+\tfrac12[L(L+1)+l_2(l_2+1)-l_1(l_1+1)]C_{l_2}^{TT}.
$$

The code evaluates this sum via products of Legendre series, exploiting
$\int_{-1}^1 P_{l_1}P_{l_2}P_L\,d\mu=2(3j)^2$. It computes the Gaussian
marked spectrum from $[V C_L^{(T_f+S)(T_f+S)}+W_{L,\mathrm{raw}}^{qq}]/A^2$.
That Gaussian baseline is a prediction for fixed normalization, not the
phase-subtracted signal.

## Initial primary-only calculation

`linear_mark.py` evaluates the leading *primary pairing* of the lensing
trispectrum in the flat-sky approximation. It is an initial diagnostic, not
the full theoretical prediction for the saved phase-control-subtracted
ensemble. In particular it omits the secondary trispectrum pairings, finite
phase-control bias, realization-dependent normalization and spherical and
pixelization corrections. The comparison uses the unlensed spectrum and a
fixed ensemble variance; it should not be interpreted as a goodness-of-fit
test or as an estimate of the size of any one omitted effect.

For each output wavevector L, the lensing response of the quadratic field is

$$
R_q(L)=\frac{1}{\sigma^2}\int\frac{d^2\ell}{(2\pi)^2}
 P_\ell P_{|\mathbf L-\boldsymbol\ell|}
 \frac{W_\ell+W_{|\mathbf L-\boldsymbol\ell|}}{2}
 [\mathbf L\!\cdot\!\boldsymbol\ell\,C_\ell^{TT}
 +\mathbf L\!\cdot\!(\mathbf L-\boldsymbol\ell)\,
 C_{|\mathbf L-\boldsymbol\ell|}^{TT}],
$$

where $P$ is the input passband, $\sigma^2$ is the full-sky ensemble
variance of the filtered primary, and $W$ is the mark smoothing window. The
computed marked contribution is $C_L^{\phi\phi}R_q(L)^2/(1+u)^2$, with
$u=\langle\delta s\rangle$ evaluated from the same ensemble spectrum. The
raw CAMB $C_\ell$ conventions and cosmology match the ensemble runner.

From the repository root:

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=/private/tmp/mpl_theory \
  /Users/jarmijo/anaconda3/envs/react/bin/python -m theory_predictions.linear_mark
/Users/jarmijo/anaconda3/envs/react/bin/python -m unittest theory_predictions.test_linear_mark
```

The output CSV and figure compare $2L+1$-weighted theory bins with the
1000-pair linear-mark mean and seed-based SEM. `--radial`, `--angular`, and
`--samples-per-bin` set quadrature resolution; repeat at higher resolution to
check convergence. The inputs are deterministic; no new sky simulations are
run. CAMB uses the same configured cosmological parameters as the ensemble
runner, but reproducing the precise saved input spectra would be preferable
if those spectra are recovered from the original run directories.

For the baseline configuration, doubling the default radial and angular
resolution and increasing the number of samples per bin from 9 to 17 changed
the predicted bin values by less than 1% (the largest relative change is in
the final, low-amplitude bin). This checks the numerical integral for this
approximation; it does not validate the omitted physics or the comparison to
the complete simulation estimator. In the first output bin the primary term
is $4.72\times10^{-8}$ versus a simulation mean of
$(9.38\pm0.10)\times10^{-8}$; the difference cannot be assigned to a specific
omitted contribution from this calculation alone.

## Audit of the omitted pairings

`python -m theory_predictions.audit_pairings` computes the sum of the other
two leading-order flat-sky lensing trispectrum pairings with four independent
scrambled Sobol integrations. Its output is `output/pairing_audit.csv`.
The complete leading-order trispectrum has the structure

$$
T(\mathbf l_1,\mathbf l_2,\mathbf l_3,\mathbf l_4)
=C^{\phi\phi}_{|\mathbf l_1+\mathbf l_2|}f_{12}f_{34}
+C^{\phi\phi}_{|\mathbf l_1+\mathbf l_3|}f_{13}f_{24}
+C^{\phi\phi}_{|\mathbf l_1+\mathbf l_4|}f_{14}f_{23},
$$

where $f_{ij}=(\mathbf l_i+\mathbf l_j)\cdot\mathbf l_i C^{TT}_{l_i}
+(\mathbf l_i+\mathbf l_j)\cdot\mathbf l_j C^{TT}_{l_j}$.
The original calculation included only the first term. For symmetric q
weights the two remaining terms have equal integrals, so the audit computes
one and multiplies it by two. This factor of two applies to the secondary
integral, not to the original primary prediction. Internal diagonals can
reach twice the temperature cutoff; the audit requests CAMB spectra through
6000 and retains temperature modes only through 3000.

The plot uses `paired_linear_auto_residual` from the linear follow-up, not
the nonlinear `paired_marked` data. Both primary and secondary terms use the
linear coefficient $(1+u)^{-2}$. The factor 1/2 in the symmetrized q weight
does not discard a pairing: it averages the two equivalent orderings of the
same product.

At output L=59.5 the primary and secondary-sum estimates are respectively
4.813 and 4.417 in units of $10^{-8}$, giving 9.230, close to the first-bin
simulation mean 9.376. At L=149.5 they are 2.356 and 2.954, giving 5.310,
versus a corresponding bin mean 5.413. These are center evaluations, not
band averages. The Sobol replicate SEMs estimate integration uncertainty
only. Agreement at this level points to the omitted pairings as the major
source of the earlier discrepancy, but precise residuals still require bin
averaging, quadrature convergence, phase-control and realized-normalization
treatment, and checks of the leading-order/flat-sky approximations.
