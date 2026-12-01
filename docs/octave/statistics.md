# Statistics compatibility

Baseline line numbers refer to `29b9689964af8f78dc6da777a43756095c8299ab`. The scope is all 26 MATLAB files under statistics. The table lists baseline sites for language, toolbox, table-provider, native binary and parallel facilities whose availability or semantics were checked. Numeric MATLAB functions that GNU Octave implements directly are otherwise retained. 

## Observed execution

- GNU Octave 9.4, Tablicious (source checkout), R 4.5.0, lme4 1.1-37. The public LME wrapper automatically selected R, running one R process per observed/permuted map, fitting columns sequentially and returning slope beta/t and TFCE adjusted p. Missing R or a failed fit raises a diagnostic. This path can be slower for many permutations. No participant identifiers leave the local machine.
- GNU Octave 11.3, statistics 2.1.2, datatypes 1.6.2. The same wrapper automatically selected fitlmematrix; slope and t were checked against an independent profiled block-covariance likelihood under three random structures/methods. The test runs all the way through permutations and adjusted p in both versions.
- On a deterministic 12-subject unbalanced fixture, reference slope/t were 0.67114785 / 17.388661 (REML random intercept), 0.67950327 / 6.931801 (REML independent intercept and slope), and 0.67745211 / 7.268717 (ML correlated intercept and slope). Reported betas on both engines agreed within 0.00005 and t statistics within 0.002. These tolerances reflect differences between optimizers. Singular R fits are reported on the corresponding design.
- Tests cover built-in and fallback bisquare regression, Pearson, Spearman and Kendall, tied pairs, rank-weighted phase, a named categorical subject ID, multi-column responses and recovery of coefficients in measurement units. There is no test of MATLAB's licensed runtime in this environment.
- Input contracts for external fitters are documented by [GNU Octave fitlmematrix](https://gnu-octave.github.io/statistics/fitlmematrix.html), [GNU Octave robustfit](https://gnu-octave.github.io/statistics/robustfit.html), and [R lme4 lmer](https://lme4.github.io/lme4/reference/lmer.html).

## Baseline sites

| Source | Line | Facility | Disposition |
|---|---:|---|---|
| `statistics/hnf_statistics/hnf_ept_TFCE_corr.m` | 74 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/hnf_statistics/hnf_ept_TFCE_glm.m` | 43 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/hnf_statistics/hnf_ept_TFCE_indsamples.m` | 101 | `ept_ChN2` | Electrode topologies can use pinned EPT neighbour estimator; general cross-platform TFCE support is documented in the TFCE audit. |
| `statistics/hnf_statistics/hnf_ept_TFCE_indsamples.m` | 141 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/hnf_statistics/hnf_ept_TFCE_indsamples_par.m` | 101 | `ept_ChN2` | Electrode topologies can use pinned EPT neighbour estimator; general cross-platform TFCE support is documented in the TFCE audit. |
| `statistics/hnf_statistics/hnf_ept_TFCE_indsamples_par.m` | 145 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 36 | `fitlme` | Octave statistics fitlmematrix or R lme4. Matrix predictors have the same order as the returned estimates and t statistics. Full random slopes share one block. Independent intercept and slopes each get a block. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 37 | `fitlme` | Octave statistics fitlmematrix or R lme4. Matrix predictors have the same order as the returned estimates and t statistics. Full random slopes share one block. Independent intercept and slopes each get a block. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 65 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 111 | `ept_ChN2` | Electrode topologies can use pinned EPT neighbour estimator; general cross-platform TFCE support is documented in the TFCE audit. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 347 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 376 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 376 | `categorical` | Use Octave datatypes or Tablicious on table-facing paths. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 383 | `fitlme` | Octave statistics fitlmematrix or R lme4. Matrix predictors have the same order as the returned estimates and t statistics. Full random slopes share one block. Independent intercept and slopes each get a block. |
| `statistics/hnf_statistics/hnf_ept_TFCE_lme.m` | 383 | `CovariancePattern` | MATLAB fitlme branch only. Octave splits diagonal random effects into independent grouping terms. R lme4 uses independent numeric random terms. |
| `statistics/hnf_statistics/hnf_ept_TFCE_onesample.m` | 98 | `ept_ChN2` | Electrode topologies can use pinned EPT neighbour estimator; general cross-platform TFCE support is documented in the TFCE audit. |
| `statistics/hnf_statistics/hnf_ept_TFCE_onesample.m` | 139 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/hnf_statistics/hnf_ept_TFCE_onesample_par.m` | 98 | `ept_ChN2` | Electrode topologies can use pinned EPT neighbour estimator; general cross-platform TFCE support is documented in the TFCE audit. |
| `statistics/hnf_statistics/hnf_ept_TFCE_onesample_par.m` | 143 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/hnf_statistics/hnf_tfce_options.m` | 3 | `inputParser` | Core Octave; nf_stregress registers progress first to work around GNU 9.4 exact-prefix validator bug while retaining abbreviations. |
| `statistics/hnf_statistics/hnf_tfce_options.m` | 22 | `ept_ChN2` | Electrode topologies can use pinned EPT neighbour estimator; general cross-platform TFCE support is documented in the TFCE audit. |
| `statistics/hnf_statistics/hnf_tfce_transformation.m` | 28 | `ept_mex_TFCE2D` | See TFCE transform audit for cross-runtime signed cluster kernel and fallback. |
| `statistics/hnf_statistics/hnf_tfce_transformation.m` | 30 | `ept_mex_TFCE3D` | See TFCE transform audit for cross-runtime signed cluster kernel and fallback. |
| `statistics/nf_corr_TFCE.m` | 34 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_corr_TFCE.m` | 78 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_corr_TFCE.m` | 199 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_corr_TFCE.m` | 277 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_corr_TFCE.m` | 315 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_corr_TFCE.m` | 628 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_corr_TFCE.m` | 804 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/nf_glm_TFCE.m` | 88 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_glm_TFCE.m` | 160 | `norminv` | Signed z from corrected two-sided p uses sqrt(2)*erfcinv(p). |
| `statistics/nf_glm_TFCE.m` | 228 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_glm_TFCE.m` | 313 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_glm_TFCE.m` | 360 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_glm_TFCE.m` | 434 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_glm_TFCE.m` | 503 | `norminv` | Signed z from corrected two-sided p uses sqrt(2)*erfcinv(p). |
| `statistics/nf_glm_TFCE.m` | 872 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/nf_lme_TFCE.m` | 68 | `fitlme` | Octave statistics fitlmematrix or R lme4. Matrix predictors have the same order as the returned estimates and t statistics. Full random slopes share one block. Independent intercept and slopes each get a block. |
| `statistics/nf_lme_TFCE.m` | 69 | `fitlme` | Octave statistics fitlmematrix or R lme4. Matrix predictors have the same order as the returned estimates and t statistics. Full random slopes share one block. Independent intercept and slopes each get a block. |
| `statistics/nf_lme_TFCE.m` | 72 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_lme_TFCE.m` | 73 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/nf_lme_TFCE.m` | 86 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_lme_TFCE.m` | 107 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_lme_TFCE.m` | 112 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_lme_TFCE.m` | 147 | `height` | Table method supplied by datatypes or Tablicious. |
| `statistics/nf_lme_TFCE.m` | 150 | `height` | Table method supplied by datatypes or Tablicious. |
| `statistics/nf_lme_TFCE.m` | 154 | `height` | Table method supplied by datatypes or Tablicious. |
| `statistics/nf_lme_TFCE.m` | 191 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_lme_TFCE.m` | 192 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_lme_TFCE.m` | 287 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_lme_TFCE.m` | 307 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_lme_TFCE.m` | 602 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_lme_TFCE.m` | 616 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_lme_TFCE.m` | 647 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_lme_TFCE.m` | 652 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_lme_TFCE.m` | 674 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_lme_TFCE.m` | 686 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/nf_lme_TFCE.m` | 699 | `iscategorical` | Provided by datatypes or Tablicious on table-facing paths. |
| `statistics/nf_lme_TFCE.m` | 700 | `grp2idx` | hnf_subject_codes explicitly uses declared category order and preserves undefined labels. Avoids unsupported categorical grp2idx in older statistics. |
| `statistics/nf_lme_TFCE.m` | 704 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_lme_TFCE.m` | 705 | `categorical` | Use Octave datatypes or Tablicious on table-facing paths. |
| `statistics/nf_lme_TFCE.m` | 705 | `grp2idx` | hnf_subject_codes explicitly uses declared category order and preserves undefined labels. Avoids unsupported categorical grp2idx in older statistics. |
| `statistics/nf_lme_TFCE.m` | 710 | `categorical` | Use Octave datatypes or Tablicious on table-facing paths. |
| `statistics/nf_lme_TFCE.m` | 710 | `grp2idx` | hnf_subject_codes explicitly uses declared category order and preserves undefined labels. Avoids unsupported categorical grp2idx in older statistics. |
| `statistics/nf_lme_TFCE.m` | 753 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/nf_makefactorialdesign.m` | 92 | `inputParser` | Core Octave; nf_stregress registers progress first to work around GNU 9.4 exact-prefix validator bug while retaining abbreviations. |
| `statistics/nf_makefactorialdesign.m` | 167 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_makefactorialdesign.m` | 266 | `categorical` | Use Octave datatypes or Tablicious on table-facing paths. |
| `statistics/nf_makefactorialdesign.m` | 266 | `grp2idx` | hnf_subject_codes explicitly uses declared category order and preserves undefined labels. Avoids unsupported categorical grp2idx in older statistics. |
| `statistics/nf_makefactorialdesign.m` | 281 | `array2table` | Use Octave datatypes or Tablicious. |
| `statistics/nf_makefactorialdesign.m` | 288 | `addvars` | Pass a cell containing the new name, including for a single subject column. Confirmed on both table providers. |
| `statistics/nf_makefactorialdesign.m` | 288 | `categorical` | Use Octave datatypes or Tablicious on table-facing paths. |
| `statistics/nf_makefactorialdesign.m` | 290 | `addvars` | Pass a cell containing the new name, including for a single subject column. Confirmed on both table providers. |
| `statistics/nf_makefactorialdesign.m` | 330 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_makefactorialdesign.m` | 341 | `struct2table` | Use Octave datatypes or Tablicious. |
| `statistics/nf_makefactorialdesign.m` | 346 | `struct2table` | Use Octave datatypes or Tablicious. |
| `statistics/nf_makefactorialdesign.m` | 352 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/nf_makefactorialdesign.m` | 364 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_makefactorialdesign.m` | 368 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_makefactorialdesign.m` | 438 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_makefactorialdesign.m` | 448 | `iscategorical` | Provided by datatypes or Tablicious on table-facing paths. |
| `statistics/nf_makefactorialdesign.m` | 449 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_makefactorialdesign.m` | 462 | `categorical` | Use Octave datatypes or Tablicious on table-facing paths. |
| `statistics/nf_makefactorialdesign.m` | 462 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_makefactorialdesign.m` | 486 | `iscategorical` | Provided by datatypes or Tablicious on table-facing paths. |
| `statistics/nf_makefactorialdesign.m` | 486 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_makefactorialdesign.m` | 488 | `categorical` | Use Octave datatypes or Tablicious on table-facing paths. |
| `statistics/nf_makefactorialdesign.m` | 488 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_makefactorialdesign.m` | 495 | `mean` | Base Octave 9.4/11.3 supports omitnan. Standardized design now computes finite moments in scaled units. |
| `statistics/nf_makefactorialdesign.m` | 496 | `std` | Base Octave 9.4/11.3 supports omitnan. Standardized design now computes finite moments in scaled units. |
| `statistics/nf_makefactorialdesign.m` | 516 | `mean` | Base Octave 9.4/11.3 supports omitnan. Standardized design now computes finite moments in scaled units. |
| `statistics/nf_makefactorialdesign.m` | 517 | `std` | Base Octave 9.4/11.3 supports omitnan. Standardized design now computes finite moments in scaled units. |
| `statistics/nf_makefactorialdesign.m` | 519 | `mean` | Base Octave 9.4/11.3 supports omitnan. Standardized design now computes finite moments in scaled units. |
| `statistics/nf_makefactorialdesign.m` | 520 | `std` | Base Octave 9.4/11.3 supports omitnan. Standardized design now computes finite moments in scaled units. |
| `statistics/nf_makefactorialdesign.m` | 623 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_makefactorialdesign.m` | 628 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_makefactorialdesign.m` | 644 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_stregress.m` | 23 | `inputParser` | Core Octave; nf_stregress registers progress first to work around GNU 9.4 exact-prefix validator bug while retaining abbreviations. |
| `statistics/nf_stregress.m` | 168 | `istable` | Use isa(value,'table'). Numeric callers run on base Octave. Actual table input requires datatypes or Tablicious. |
| `statistics/nf_stregress.m` | 170 | `height` | Table method supplied by datatypes or Tablicious. |
| `statistics/nf_stregress.m` | 171 | `height` | Table method supplied by datatypes or Tablicious. |
| `statistics/nf_stregress.m` | 176 | `table2array` | Method supplied by the loaded table package. |
| `statistics/nf_stregress.m` | 206 | `table` | Constructors and table methods require datatypes or Tablicious on public table workflows. The internal formula table is used only with MATLAB fitlme. |
| `statistics/nf_stregress.m` | 337 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_stregress.m` | 400 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_stregress.m` | 619 | `norminv` | Signed z from corrected two-sided p uses sqrt(2)*erfcinv(p). |
| `statistics/nf_stregress.m` | 648 | `gcp` | Already existence-guarded. Octave uses the serial branch. |
| `statistics/nf_stregress.m` | 660 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/nf_stregress.m` | 668 | `robustfit` | Use builtin package estimator when available. Older GNU Octave uses hnf_robustfit default leverage-adjusted bisquare IRLS (coefficients only). |
| `statistics/nf_stregress.m` | 689 | `robustfit` | Use builtin package estimator when available. Older GNU Octave uses hnf_robustfit default leverage-adjusted bisquare IRLS (coefficients only). |
| `statistics/nf_stregress.m` | 705 | `corr` | Two-argument Octave corr lacks MATLAB type syntax on older releases. hnf_stats_corr implements scaled Pearson, average-rank Spearman and pair-counting Kendall tau-b. |
| `statistics/nf_stregress.m` | 707 | `corr` | Two-argument Octave corr lacks MATLAB type syntax on older releases. hnf_stats_corr implements scaled Pearson, average-rank Spearman and pair-counting Kendall tau-b. |
| `statistics/nf_stregress.m` | 725 | `gcp` | Already existence-guarded. Octave uses the serial branch. |
| `statistics/nf_stregress.m` | 737 | `parfor` | Parsed as serial by GNU Octave. MATLAB parallel behavior retained. R fits are serial within each map. |
| `statistics/nf_stregress.m` | 763 | `robustfit` | Use builtin package estimator when available. Older GNU Octave uses hnf_robustfit default leverage-adjusted bisquare IRLS (coefficients only). |
| `statistics/nf_stregress.m` | 829 | `robustfit` | Use builtin package estimator when available. Older GNU Octave uses hnf_robustfit default leverage-adjusted bisquare IRLS (coefficients only). |
| `statistics/nf_stregress.m` | 914 | `corr` | Two-argument Octave corr lacks MATLAB type syntax on older releases. hnf_stats_corr implements scaled Pearson, average-rank Spearman and pair-counting Kendall tau-b. |
| `statistics/nf_stregress.m` | 954 | `tcdf` | Pearson two-sided t tail uses the regularized incomplete beta function in base MATLAB/Octave. |
| `statistics/nf_stregress.m` | 1004 | `tiedrank` | Base-Octave ranks assigns average ranks to tied finite observations. MATLAB keeps tiedrank. |
| `statistics/nf_tfstats_apply.m` | 28 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_tfstats_apply.m` | 45 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_tfstats_apply.m` | 54 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_tfstats_apply.m` | 63 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_tfstats_apply.m` | 78 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_tfstats_apply.m` | 83 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_tfstats_apply.m` | 86 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
| `statistics/nf_tfstats_apply.m` | 91 | `string` | Octave table-provider string supports label comparisons. LME ID inference lowercases the underlying cell labels directly. |
| `statistics/nf_tfstats_apply.m` | 104 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_tfstats_apply.m` | 135 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_tfstats_apply.m` | 159 | `matlab.lang.makeValidName` | GNU Octave 9.4 core implements this package function. |
| `statistics/nf_tfstats_apply.m` | 268 | `isstring` | Base predicate exists on both runtimes. Table-backed arrays require the matching provider. |
