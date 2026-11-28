# Spatial resolution from controlled spectral loss: pilot results

MaNGA 8602-12705 is resolved on a native 74 × 74 spatial grid with 4,563 wavelengths. Its full-spectrum chronological hierarchy has a visually useful eight-region cut, but the curve of in-sample reconstruction error cannot establish that eight is the coarsest defensible resolution. A small region can improve the fit by absorbing noise, while a faint structure can disappear with little change in the galaxy-wide mean loss. The decision must therefore concern measured spectral loss on a fixed footprint, with local structure and instrumental resolution stated separately.

## Decision rule

Let \(\hat f_k\) be the reconstruction at chronological cut \(k\), and let \(K\) be the finest evaluated cut. An independently measured, aligned validation cube \(Y\) supplies the excess loss

\[
\widehat\Delta_k=\frac{1}{W}\sum_{(i,j)\in\mathcal O}w_j\left[(Y_{ij}-\hat f_{k,ij})^2-(Y_{ij}-\hat f_{K,ij})^2\right].
\]

The observed-entry set \(\mathcal O\), weights \(w_j\), and both reconstructions are fixed before examining \(Y\). Conditional on discovery, independent unbiased validation errors cancel in the expectation of this contrast; the expectation is the difference in squared error against the latent mean at the **observed** PSF and LSF. This cancellation does not make the native pixels independent. The simultaneous upper bound uses the supplied full covariance when available, an explicit independent-error declaration when justified, or a conservative bound from marginal variances. Joint Gaussian and variance-only error models use different one-sided critical values.

For a proposed global tolerance \(\tau\) and predeclared local domains \(A\) with tolerances \(\tau_A\), the candidate must satisfy

\[
U_k\leq\tau,\qquad U_{k,A}\leq\tau_A\ \text{for every }A,
\]

and pass any predeclared spatial-resolution screen. The selected count is the smallest passing \(k\); the function abstains if validation, tolerances, or admissible candidates are absent. The tolerances are scientific choices in squared feature units, not software defaults. A local mask should be fixed from independent morphology or a discovery-only rule; choosing it after seeing validation residuals would invalidate the bound.

The finite difference \(g_k=[D_{k^-}-D_k]/(k-k^-)\), where \(D\) is in-sample observed loss, is also exported. It shows the reconstruction gain from added regions. A derivative crossing becomes a selection criterion only after its comparison level is calibrated from a specified noise and spatial-covariance model. A bend in \(D_k\) alone supplies no such level.

## Controlled experiments

The fixed pilot used six 12 × 12 fields, 17 spectral samples, PSF- and LSF-convolved Gaussian lines, and independent discovery and validation noise with standard deviation 0.08. The **experiment-specific** global excess-loss tolerance was 0.025; the four-pixel faint-structure domain had tolerance 0.08. No parameter was retuned after seeing the outcomes.

| Convolved signal | Selected count | What the result establishes |
|---|---:|---|
| Homogeneous line profiles | 1 | The rule did not split this noise-only field. |
| Two discrete velocity populations | 2 | The strong controlled division was retained. |
| Continuous velocity gradient | 1 | This tolerance suppresses a real gradient. |
| Faint four-pixel component | 1 | The declared local tolerance fails to protect the rare component. |
| Asymmetric wing | 1 | Weak profile asymmetry is lost under this full-flux loss. |
| Multicomponent line | 1 | The second component is lost under this full-flux loss. |

The last four rows are negative results. A low mean spectral loss cannot by itself guarantee preservation of velocity structure or line-profile morphology. The pure SpectroPath coordinate implementation is separate from absolute-flux segmentation; its anomaly scores are descriptive and have not yet passed an observational detection-calibration study.

On the **same controlled profiles**, a diagonal Gaussian-mixture likelihood gave the following counts. [BIC](https://projecteuclid.org/journals/annals-of-statistics/volume-6/issue-2/Estimating-the-Dimension-of-a-Model/10.1214/aos/1176344136.full) is a parametric model-selection criterion; [ICL](https://doi.org/10.1109/34.865189) adds a classification-uncertainty penalty for mixture clustering; the [silhouette](https://wis.kuleuven.be/statdatascience/robust/papers/publications-1987/rousseeuw-silhouettes-jcam-sciencedirectopenarchiv.pdf/@@download/file/Rousseeuw_Silhouettes_JCAM_ScienceDirectOpenArchive_1987.pdf) measures separation under the specified Euclidean distance. The reported MDL column is **BIC/2 for this same likelihood**, an asymptotic code-length approximation, and therefore cannot count as an independent comparison with the general [minimum-description-length principle](https://doi.org/10.1016/0005-1098(78)90005-5).

| Signal | BIC / approximate MDL | ICL | Silhouette |
|---|---:|---:|---:|
| Homogeneous | 1 | 1 | 2 |
| Discrete | 2 | 2 | 2 |
| Gradient | 4 | 4 | 2 |
| Faint structure | 1 | 1 | 8 |
| Asymmetric wing | 2 | 2 | 2 |
| Multicomponent | 2 | 2 | 2 |

These likelihood rankings answer a different question from a spatially constrained loss bound. In particular, fitting four Gaussian components to a continuous gradient does not establish four astronomical populations. Applying this diagonal mixture likelihood to the observed MaNGA cube would ignore its spatial covariance and changing spectral resolution, so no observed-cube BIC or ICL count is reported.

## Entire MaNGA 8602-12705 LOGCUBE

The full-cube analysis reads DR17 FLUX, IVAR, MASK, WAVE, LSFPOST, and the r-band PSF header; a separate uncertainty diagnostic reads the sparse RCORREL table. Neither uses DAP maps or fits. The `DONOTUSE` mask bit 1024, nonpositive inverse variance, and nonfinite flux remove native entries. The wavelength vector is observed-frame vacuum; no redshift or spectral interpolation is imposed. Of the 74 × 74 spaxels, 2,769 meet the representation's fixed 70% native-channel coverage requirement. The source cube remains outside Git; the Atlas JSON contains compact maps, cuts, sampled display spectra, and provenance. Full 4,563-channel regional means are exported separately.

| Cut | Observed-entry MSE | Smallest region | Regions smaller than r-band PSF-FWHM disk area |
|---:|---:|---:|---:|
| 4 | 0.0040173 | 24 | 0 |
| 6 | 0.0021746 | 24 | 0 |
| **8** | **0.0016885** | **9** | **2** |
| 12 | 0.0014340 | 4 | 4 |

The r-band PSF header gives 2.62648 arcsec FWHM and the native WCS gives 0.5000004 arcsec per pixel. A circle of radius half the FWHM covers 21.67 pixels; the declared area screen therefore requires at least 22 pixels per region. At \(k=8\), regions of 9 and 15 spaxels fail this **necessary** screen. It is insufficient for elongated regions: their width can remain below the PSF even when their area exceeds 22 pixels. The eight-region view remains useful for inspecting the data, but its smallest regions cannot presently be treated as independent resolved structures. A screen-passing six-region cut is available for comparison; neither cut has a validated scientific-loss bound.

The in-sample derivative falls from 0.000243 to 0.0000636 mean-squared flux units per added region across the 6→8 and 8→12 intervals. It continues to fall at later cuts without a calibrated noise crossing. Thus the derivative does not uniquely select eight. The source DRP provides [sparse spatial correlations at four bands](https://www.sdss4.org/dr17/manga/manga-data/working-with-manga-data/); a direct calculation with RCORREL at its r-band reference slice increases the standard error of the eight regional mean flux densities by factors of 2.42–4.38 relative to diagonal IVAR propagation. This is a one-wavelength diagnostic, not a covariance matrix for every wavelength or a validation replicate. The PSF and LSF remain convolved in all maps and spectra.

**Current recommendation:** display \(k=8\) as the visually nominated comparison cut and expose the full hierarchy in the Atlas. Report `NO_INDEPENDENT_VALIDATION` as the scientific selection status. A defensible automatic count requires repeat observations or another independent measurement of the same spectral features, a wavelength-dependent covariance and resolution contract, and predeclared global and local tolerances. The simulations above do not yet support a package-wide automatic tolerance.

## Reproduction and scope

`prepare_manga_native_full.py` stages the unmodified DR17 LOGCUBE axes as binary arrays outside Git. `run_manga_native_full.R` runs the full native hierarchy, extracts all-channel regional spectra, and writes the compact Atlas bundle. `inspect_manga_covariance.py` evaluates the native sparse r-band correlation table. `run_controlled_resolution.R` and `compare_model_criteria.py` reproduce the controlled outcomes and the restricted model comparison. The observed examples from other IFUs and a calibrated pure SpectroPath observational study remain open tasks; the current Atlas product must not be described as their validation.

A separate direct-cube pilot applies the same chronological replay to native 12 × 12 spaxel, 5000–5100 Å cutouts from MaNGA 8602-12705, 8932-3701, and 11014-3704. Those panels test portability of the data path across three observed cubes. Their restricted spatial and spectral windows do not provide full-galaxy resolution decisions, and all three abstain without independent validation.
