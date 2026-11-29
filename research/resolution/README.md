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

### Competing gain and uncertainty curves

The independent validation cube permits a direct comparison in the same units. For consecutive evaluated cuts \(k^-<k\), define the gain per added region and its uncertainty threshold as

\[
\widehat G_k=\frac{\widehat\Delta_{k^-}-\widehat\Delta_k}{k-k^-},
\qquad T_k=c_\alpha s_k,
\]

Here \(s_k\) is the standard deviation calculated from the **single paired contrast** between the two reconstructions when its covariance is supplied or independent errors are justified. With marginal variances alone it is a conservative upper bound. Subtracting two marginal confidence bounds would give the wrong uncertainty for this contrast. The critical value makes the gain bounds simultaneous across the evaluated intervals and predeclared local domains; these bounds form a separate family from the excess-loss bounds above. A split with \(\widehat G_k>T_k\) has a positive one-sided lower bound for improvement in latent squared loss at the observed PSF and LSF, conditional on the measurement model. The candidate placed immediately before the first unsupported split is a diagnostic crossing rule, not a CAPIVARA default or an estimate of the number of physical components. If every split remains supported, the candidate is right-censored at the finest evaluated cut.

The crossing resembles a competition between useful spectral gain and measurement uncertainty. It is not evidence of a thermodynamic phase transition. A continuous velocity gradient can generate the same crossing as a discrete population, and the location depends on the candidate grid. Local gain curves can expose changes within predeclared rare-structure domains, but no global crossing guarantees preservation of a faint structure. The global and local excess-loss conditions and PSF area screen therefore remain distinct scientific checks.

## Controlled experiments

The fixed pilot used six 12 × 12 fields, 17 spectral samples, PSF- and LSF-convolved Gaussian lines, and independent discovery and validation noise with standard deviation 0.08. The **experiment-specific** global excess-loss tolerance was 0.025; the four-pixel faint-structure domain had tolerance 0.08. That local domain was fixed from benchmark truth available to the simulation, not inferred from an observation. No parameter was retuned after seeing the outcomes.

| Convolved signal | Selected count | What the result establishes |
|---|---:|---|
| Homogeneous line profiles | 1 | The rule did not split this noise-only field. |
| Two discrete velocity populations | 2 | The strong controlled division was retained. |
| Continuous velocity gradient | 1 | This tolerance suppresses a real gradient. |
| Faint four-pixel component | 1 | The declared local tolerance fails to protect the rare component. |
| Asymmetric wing | 1 | Weak profile asymmetry is lost under this full-flux loss. |
| Multicomponent line | 1 | The second component is lost under this full-flux loss. |

The last four rows are negative results. A low mean spectral loss cannot by itself guarantee preservation of velocity structure or line-profile morphology. The pure SpectroPath coordinate implementation is separate from absolute-flux segmentation; its anomaly scores are descriptive and have not yet passed an observational detection-calibration study.

The paired-gain crossing and 24 further independent discovery/validation realizations per signal gave:

| Signal | Pilot candidate | 24 repeats, original grid | 24 repeats, cuts 1–16 evaluated |
|---|---:|---|---|
| Homogeneous | 1 | 1: 24 | 1: 24 |
| Discrete | 2 | 2: 23; 3: 1 | 2: 23; 3: 1 |
| Gradient | 8 | 6: 11; 8: 13 | 4: 1; 5: 5; 6: 10; 7: 8 |
| Faint structure | 1 | 1: 24 | 1: 24 |
| Asymmetric wing | 2 | 2: 24 | 2: 24 |
| Multicomponent line | 2 | 2: 24 | 2: 24 |

These candidates do not replace the tolerance selections. For the gradient, the two grids disagreed in 17/24 repeats; the pilot result itself moved from 8 to 5. A first-crossing rule is unstable for a smooth gradient even under this simple measurement model. Its apparent eight-region answer cannot be transferred to MaNGA 8602-12705.

The simulations convolve the latent spectra with declared PSF and LSF kernels before adding independent Gaussian measurement noise. They test the direct contrast and its uncertainty calculation under that declared model; they do not test correlated detector errors, uncertain PSF/LSF estimates, missing spectral channels, or the frequency of rare structures in a survey. The figure `competing-curves.pdf` shows partitions estimated from noisy discovery cubes beside the held-out gain (blue) and uncertainty threshold (terracotta). Its signed pseudo-logarithmic ordinate retains squared-flux tick labels while exposing small crossings and negative gains. Dashed lines mark research candidates. The controlled truth is available to the experiment but is not plotted as an observed measurement; the faint component remains missed.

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

The original full-cube hierarchy supplies the observed reconstruction-gain curve but no held-out gain: every exposure entered that hierarchy. It retains `NO_INDEPENDENT_VALIDATION` as its selection status. The disjoint-exposure experiment below constructs new discovery hierarchies rather than reusing the original eight-region labels in validation.

## Disjoint-exposure test on the entire native MaNGA cube

The [DR17 LOGRSS file](https://data.sdss.org/sas/dr17/manga/spectro/redux/v3_1_1/8602/stack/manga-8602-12705-LOGRSS.fits.gz) contains nine exposures in three complete N/S/E dither sets. Each experiment combines two sets for discovery and reserves the third for scoring; all three choices of held-out set were run. The [MaNGA DRP reconstruction](https://www.sdss.org/wp-content/uploads/2016/07/law_arxiv.pdf) uses wavelength-dependent fiber positions, a Gaussian spatial weight with 0.7 arcsec scale truncated at 1.6 arcsec, and the conversion from fiber to 0.5-arcsec spaxel flux. The split builder applies those operations at every one of the 4,563 native observed-vacuum wavelengths on the released 74 × 74 grid. Recombining all nine exposures reproduces 32 checked released-cube slices with median RMS flux difference \(2.58\times10^{-8}\) and maximum \(2.27\times10^{-5}\) in the native flux unit. The source RSS and reconstructed split cubes remain outside Git.

The joint discovery/validation mask determines a fixed observed-entry domain for each fold before scoring flux. The three discovery hierarchies contain 3,169, 3,175, and 3,112 eligible spaxels; their held-out scores use 14.41, 14.42, and 14.13 million native entries, respectively. A region reconstruction is the discovery mean at each wavelength. The reported gain is the paired held-out squared-loss difference per added region. The uncertainty calculation passes that linear contrast through the wavelength-specific RSS-to-cube weights, thereby retaining **within-channel spatial covariance** under the assumption of independent fiber errors. One threshold additionally assumes independent wavelength errors; the other permits arbitrary cross-wavelength correlation through a Cauchy variance bound. Both use a simultaneous one-sided Gaussian critical value and are conditional sensitivity calculations, because the RSS spectral covariance and shared calibration errors have not been established.

| Held-out dither set | Eligible spaxels | Held-out MSE at 8 | Crossing if channels independent | Crossing with arbitrary channel correlation | Regions at 8 below 22-pixel PSF-area screen |
|---:|---:|---:|---:|---:|---:|
| 1 | 3,169 | 0.0033290 | 64, right-censored | 24 | 1 |
| 2 | 3,175 | 0.0030383 | 48 | 12 | 0 |
| 3 | 3,112 | 0.0039285 | 48 | 24 | 2 |

Here a crossing count is the cut immediately before the first candidate interval whose held-out gain fails to exceed its threshold. The independent-channel result for set 1 has no crossing through 64. The held-out loss continues decreasing past eight regions in every fold, so the real data do not validate an elbow at eight. The conservative crossing moves from 12 to 24 as the held-out set changes, and the independent-channel assumption moves the count to at least 48. If every fold must support a refinement, with the Gaussian threshold adjusted across all 33 fold-by-interval contrasts, the first unsupported interval is 12→16 and the **across-fold crossing candidate is 12**. This gives the requested numerical candidate without treating an unstable crossing as a physical resolution. A distribution-free Cantelli critical value would move the conservative crossings still earlier. The candidate grid, error law, and spectral covariance model therefore change the answer materially.

The spatial-resolution constraint also matters. The 22-pixel screen is the area of a disk with radius half the **released full-cube** r-band PSF FWHM; it is necessary, not sufficient, for resolving a region. At eight regions, one or two regions fall below that area in two discovery folds. Their shapes and the subset PSFs have not been matched. The median incident r-band PSF FWHM recorded for discovery and held-out exposures differs by up to 0.062 arcsec across folds; the median native LSFPOST differs by up to 0.032 spectral pixel. Wavelength-dependent PSF and LSF matching, spectral covariance, and common calibration have not been resolved. Consequently the held-out curves are real-observation diagnostics, **not** validated estimates of latent loss at a common instrumental resolution.

The [three-fold figure](../../inst/atlas/data/8602-12705/resolution-evidence.pdf) shows actual 4-, 8-, and 12-region partitions from the third discovery split, held-out losses for all splits, gain against the conservative threshold, and minimum region area. Solid curves are gains; dotted curves are the uncertainty thresholds under the stated RSS model. Open downward triangles denote nonpositive gain at the plot floor. The dashed vertical line marks the user-nominated eight-region display cut; the dash-dot line on the gain panel marks the across-fold candidate at 12. Region colors are categorical labels, not physical classes. The associated [CSV](../../inst/atlas/data/8602-12705/resolution-evidence-summary.csv) records the counts, scores, and exposure-level PSF/LSF summaries. The Atlas displays these as a separate exposure-held-out diagnostic; its resolution slider still selects the full nine-exposure partition.

**Current numeric suggestions:** the three-fold competing-curve criterion nominates \(k=12\) under its stated Gaussian and covariance assumptions; the Atlas opens at the user-nominated \(k=8\) exploratory display cut because its spatial structure is useful to inspect. Show the 4- and 6-region comparisons and the failing small-region markers. Neither number is a scientifically selected spatial resolution. The `partition_resolution()` selection remains an abstention until a matched-resolution validation contract, calibrated spectral covariance, and predeclared global and local scientific-loss tolerances are available. No package-wide automatic default follows from this one galaxy.

## Reproduction and scope

`prepare_manga_native_full.py` stages the unmodified DR17 LOGCUBE axes as binary arrays outside Git. `run_manga_native_full.R` runs the full native hierarchy, extracts all-channel regional spectra, and writes the compact Atlas bundle. `prepare_manga_exposure_split.py`, `run_manga_exposure_split.R`, `score_manga_exposure_split.py`, and `summarize_manga_exposure_splits.py` reproduce the real three-fold experiment in that order. `inspect_manga_covariance.py` evaluates the native sparse r-band correlation table. `run_controlled_resolution.R` writes the six controlled profiles, paired-gain curves, actual partitions, 24-replicate grid-sensitivity table, and figures; `compare_model_criteria.py` reproduces the restricted model comparison. The observed examples from other IFUs and a calibrated pure SpectroPath observational study remain open tasks; the current Atlas product must not be described as their validation.

A separate direct-cube pilot applies the same chronological replay to native 12 × 12 spaxel, 5000–5100 Å cutouts from MaNGA 8602-12705, 8932-3701, and 11014-3704. Those panels test portability of the data path across three observed cubes. Their restricted spatial and spectral windows do not provide full-galaxy resolution decisions, and all three abstain without independent validation.
