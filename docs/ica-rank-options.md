# ICA rank handling

`nf_cleanic` and `nf_preprocess` accept `rankDeficiency` with two choices, `channels` and `pca`. The default is `channels`. Both choices use the same training preparation, accepted numerical rank rule and selected component classifier. Either rank policy runs with standard arithmetic by default. Set `'arithmetic','robust'` independently to opt into robust arithmetic for preprocessing or ICA.

```matlab
% Remove a verified subset of dependent channels and fit square ICA.
[EEG, report] = nf_preprocess(EEG, 'rankDeficiency', 'channels');

% Retain the channel montage and fit the measured number of components.
[EEG, report] = nf_preprocess(EEG, 'rankDeficiency', 'pca');

% The same setting works on the direct ICA entry point.
[EEG, info, model] = nf_cleanic(EEG, 'nfadjust', false, ...
    'algorithm', 'picard', 'rankDeficiency', 'pca');
```

## Channel removal

NF computes the rank of the filtered, selected ICA training data before choosing channels. The accepted rule is the minimum of the SVD-based numerical rank and the number of population-covariance eigenvalues greater than `1e-7` in squared microvolt units. Input EEG amplitudes must therefore use the expected microvolt units.

The planner reduces globally centered sample blocks to a small upper-triangular factor and performs pivoted economy QR on that factor. It uses the numeric-zero QR syntax supported by MATLAB R2021a/R2021b and GNU Octave. A full sample-by-sample Q matrix is never requested. The final physical-channel subset must pass the original rank check on the actual retained training samples.

When the first proposal fails, NF compares channel exchanges before excluding more channels. Rescue candidates are ordered by the conditional information lost when the discarded channels are predicted from those retained. This uses a declared Gaussian linear conditional model with comparison variance equal to the existing rank resolution.

For discarded channels D and retained channels S, the score is

```text
0.5 * log(det(I + Cov(X_D | X_S) / referenceVariance))
referenceVariance = 1e-7 microvolt^2
```

The score is expressed in nats per sample. Under the fitted Gaussian model it is the conditional information between the discarded signal and a version observed through independent Gaussian comparison noise. The comparison variance specifies a resolution for the ranking. It is not an estimated sensor-noise variance. Exact predictable duplicates contribute zero, and independent residual variance contributes positive loss. This is a model-based selection score, with its assumptions stored in `info.rank.plan`.

Passing candidates must also meet the rank rule and protected-channel constraints. Recorded channel quality and eigenvalue margin resolve score ties. The bounded sequence of single exchanges and successive exclusions does not establish a globally optimal subset. No covariance loading, artificial noise or reduced cutoff is used to force a candidate through the rank test.

The final selection is applied once to both the training copy and the analysis data. The report retains indices and labels in the original pre-rank montage. Direct `nf_cleanic` output has the retained montage. With `nf_preprocess`, global interpolation restores missing channels after ICA component subtraction when `globalInterpolation` is enabled. Interpolation restores montage coverage without adding independent measurements.

An Octave shape defect in the audited EEGLAB 2026.1.0 singleton spherical-interpolation path is handled with the identical spline equations and an explicit target-by-donor reshape. Installed source is untouched. Other interpolation requests use EEGLAB directly; this dimensional correction does not change spline parameters or introduce a replacement scientific method.

## PCA reduction

PCA mode keeps all channels remaining after ordinary training-channel preparation and explicitly passes the measured rank to the ICA backend. NF forwards `pca` to the EEGLAB-compatible runica and Picard paths and `pcakeep` to AMICA. All backends must return the requested component count and a compatible mixing matrix. For example, a recording with 128 channels and measured rank 126 has 126 components with maps over 128 channels.

The ICA training copy can have different filtering and sample selection from the analysis recording. For rectangular ICA, NF therefore computes component removal from the original analysis data as

```text
Xclean = X - A(:,rejected) * W(rejected,:) * X
W = icaweights * icasphere
A = icawinv
```

This preserves analysis signal outside the fitted training subspace. EEGLAB's installed `pop_subcomp` still performs its component bookkeeping. Empty rejection lists preserve the data exactly. Square decompositions retain their established provider reconstruction behavior.

NF performs its residual correction in sample blocks. The installed `pop_subcomp` still creates its ordinary full-recording projection, so this change does not bound all provider memory use. The existing error when a classifier rejects every component also remains; an unsuccessful numerical-rank repair is reported separately.

NF validates component counts separately from channel counts. The existing native NF classifiers support rectangular matrices. Official ADJUST and MADE adjusted_ADJUST have known rectangular-ICA errors, so `rankDeficiency='pca'` cannot be combined with either published route. NF checks these option combinations before filtering, dependency checks or ICA fitting, even if a particular recording might later prove full rank. The error names both options and recommends `rankDeficiency='channels'`. No adapter, rewritten dependency or silent substitution of an NF classifier is used.

| Classifier request | `channels` | `pca` |
| --- | --- | --- |
| Official `adjust` | Allowed with installed dependencies | Rejected before processing |
| Official `adjustedadjust` / `made` aliases | Allowed with installed dependencies | Rejected before processing |
| Explicit native `nfadjust` / `nfadjustedadjust` | Allowed | Allowed |
| ICLabel, MARA, FASTER | Allowed with installed dependencies | Allowed with installed dependencies |

The native NF methods are distinct choices. Their availability does not change the method requested by an official ADJUST or MADE option. A dependency or unsupported-runtime error remains explicit.

## Required channels and unsuccessful repair

`rankProtectedChannels` accepts channel labels or indices in the input montage. NF preserves these channels during rank-based exclusions. Preprocessing also resolves explicitly selected epoch-detector channels by label, and FASTER's explicitly requested EOG channels are protected. Channels excluded for numerical dependence have their own report category, separate from ordinary bad-channel classifications.

```matlab
[EEG, report] = nf_preprocess(EEG, ...
    'rankDeficiency', 'channels', ...
    'rankProtectedChannels', {'Fp1','Fp2'});
```

If the training rank is below two, required channels are unavailable, or the channel search finds no acceptable montage, NF retains the recording with ICA marked not applied. It emits a warning, stores the reason, and marks the preprocessing result and QC for review. Channel mode does not silently switch to PCA. Inspect the stage status before interpreting the output as ICA-cleaned data.

Rank protection does not override artifact-channel removal before ICA. If earlier preprocessing already removed an explicitly required detector or protected channel, `nf_preprocess` reports that incompatible request before fitting ICA, with the missing labels. It does not silently apply the numeric request to different electrodes.

```matlab
report.steps.ica.applied
report.steps.ica.status
report.steps.ica.reason
report.ica.rank
```

For direct calls, the corresponding fields are `info.applied`, `info.status`, `info.reason` and `info.rank`. A successful report includes the requested mode, accepted rank, final channel exclusions and the actual component count. A saved pre-subtraction model continues to describe the original fitted components for QC. Final montage interpolation and rereferencing clear the analysis dataset's stale ICA fields.

The sample-count-to-rank-squared criterion remains a warning. Selecting PCA or changing a sufficiency threshold does not create additional training samples.

## Verification

The ordinary tests exercise both choices and arithmetic modes, all three ICA algorithm interfaces, exact and near dependencies, conditional-information ranking, protected channel mappings, unsuccessful repair, behavior/sample bookkeeping and retained analysis residuals. They also check that incompatible published-classifier options fail before processing. Test provider sources are inert templates and are materialized only in temporary directories.

Optional tests can use an installed EEGLAB and the actual ICA or classifier providers.

```matlab
addpath('tests')
test_nf_ica_real_providers(eeglabDir, picardDir, amicaDir)
test_nf_ica_classifier_providers(eeglabDir, adjustDir, madeDir, fasterDir, maraDir)
```

The provider tests use short synthetic runs to verify shapes, calls and signal preservation. They do not establish convergence or physiological validity for a recording. External classifier runtimes still need their own dependencies. Published ADJUST and MADE are not adapted for rectangular inputs. Full MARA requires its released MATLAB APIs. Full ICLabel neural inference depends on its MatConvNet runtime. The tests report unavailable provider paths explicitly.

MATLAB R2021a and R2025b both passed the synthetic rank-planning, classifier-option, component-subtraction and preprocessing regression tests. GNU Octave 9.4 and 11.3 also ran the installed runica, Picard and AMICA providers on synthetic recordings with both rank policies and both arithmetic modes. These runs did not include the recording that prompted the original rank report. [MATLAB qualification workflow](../.github/workflows/numerical-checks.yml)

MathWorks documents the numeric-zero economy QR form for MATLAB R2021b. The newer `econ` syntax was introduced in R2022a. [R2021b QR documentation](https://www.mathworks.com/help/releases/R2021b/matlab/ref/qr.html)
