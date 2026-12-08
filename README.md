# NeuroFreq
NeuroFreq is an open-source MATLAB and GNU Octave toolbox for flexible time-frequency analysis of human brain electrophysiological fields recorded using EEG, MEG, and ECoG.

<img src="./nf_logo.png" width="200" height="200">

Time-frequency (TF) analysis is a vital tool for interpreting brain electrophysiological data including electroencephalography (EEG) and magnetoencephalography (MEG), but insights offered by TF analysis are tempered by practical challenges and inconsistencies in the application of these methods. For one example, there are many different algorithms for time-frequency analysis, and each of them has distinct strengths and weaknesses. Existing software packages largely remove the freedom of choice to go between these different transforms because they only include one or at most a few options for TF transformation. NeuroFreq includes a greater variety of time-frequency transformation algorithms than existing toolboxes, and is flexible with the capability to run both linear and quadratic time-frequency transformations.

<img src="./nf_table.png" width="500" height="200">

The NeuroFreq Toolbox is described in the accompanying preprint: https://www.biorxiv.org/content/10.1101/2023.11.01.565154v2. Read the NeuroFreq documentation at: https://neurofreq-public.readthedocs.io/en/latest/index.html. The documentation includes tutorials for common analyses as well as more information on the core functions of NeuroFreq.

## GNU Octave and arithmetic modes

From the NeuroFreq root, run `TF = nf_run('nf_tftransform', EEG, 'method', 'wavelet', 'freqs', [4 8 12]);`. The [Octave compatibility audit](docs/octave/README.md) lists the package requirements, MATLAB-specific calls, substitutions and remaining limits for each analysis.

NeuroFreq uses standard arithmetic by default in MATLAB and GNU Octave. The robust arithmetic routines are available for comparison while their use in EEG awaits validation and peer review. To reproduce the arithmetic used by the previous default, pass `'arithmetic','robust'` to the outermost NF call. Nested calls inherit that mode unless given an explicit override.

```matlab
s = nf_run('nf_tftransform', EEG, 'method','stft');  % 'arithmetic','standard'
r = nf_run('nf_tftransform', EEG, 'method','stft', 'arithmetic','robust');
% Direct calls to numerical helpers follow the same rule.
P = hnf_robpinv(A);                         % standard pseudoinverse
Pr = hnf_robpinv(A, 'arithmetic','robust');
```

`'method','robust'` in single-trial regression still selects the statistical estimator. Either arithmetic mode can fit it. [Standard formulas and measured costs](docs/arithmetic/conventional-formulas.md).

The [arithmetic audit](docs/arithmetic/README.md) indexes operations by file, function and position. The [arithmetic library](docs/arithmetic/library.md) documents the `hnf_rob*` contracts. The [native performance review](docs/arithmetic/native.md) includes timings, numerical checks and commands to reproduce them.

## ICA rank handling

Preprocessing and direct ICA calls accept `'rankDeficiency','channels'` or `'rankDeficiency','pca'`. Channel mode uses compatible economy QR and verified channel exclusions. PCA mode retains the montage and fits the accepted numerical rank. Both record the fitted dimensions, and rectangular component subtraction preserves analysis signal outside the training subspace. See the [options, recovery status and examples](docs/ica-rank-options.md).

## Install NeuroFreq in MATLAB

Open the NeuroFreq folder in the MATLAB desktop and run:

```matlab
report = nf_install;
```

The installer compares the files in this folder with the latest commit on NeuroFreq's GitHub default branch. If you approve an update, it verifies the download first and moves the entire old folder to a sibling named `NeuroFreq_deprecated` (numbered if necessary). Your edits, data, downloaded dependencies, and any Git history stay in that backup. The replacement is a source distribution downloaded from GitHub. If you maintain a development checkout, choose **Keep this copy** to continue working in it.

The Command Window shows which features use each package, which copy was found, and where any download went. You can point to an existing installation, keep a dependency copy with NeuroFreq, or skip a feature you do not use. For an older EEGLAB release, you can keep it, launch its updater, or install an NF-only release. Packages managed by the installer live in `dependencies/_nf_local/`. A network failure or skipped package appears in the report so you can rerun setup later.

By default the installer builds NeuroFreq's optional MEX kernels with your selected compiler. It reuses matching builds on later runs and reports each result in `report.native`. When a kernel cannot be built, the corresponding function uses its MATLAB implementation. Run `nf_install('Native','off')` to select MATLAB implementations throughout `nf_run`. GPU-array processing uses MATLAB's Parallel Computing Toolbox independently of these CPU builds.

Only the top-level NeuroFreq folder needs to stay on the MATLAB path. To run one function with the dependencies you selected, or to run an existing analysis function that contains ordinary `nf_*` calls, use:

```matlab
EEG = nf_run('nf_filter', EEG);
result = nf_run(@my_analysis, EEG);
```

`nf_run` restores the previous MATLAB path when the call returns or throws an error. To add another package to the installer, edit the catalog in [private/nf_catalog.m](private/nf_catalog.m).

# How to cite NeuroFreq
NeuroFreq is currently a preprint, and any and all input is welcome. Until NeuroFreq is published as a peer-reviewed item, please cite the preprint if you have used our software for your data analysis.
