# NeuroFreq

**Development branch — UNTESTED for production use.** This branch contains the new installer, per-machine initialization, and experimental vendor-library GPU execution for Fourier analysis, convolution, matrix algebra and axis permutations. The supported release remains on `main`. See the [development guide and validation status](docs/deployment/README.md).
NeuroFreq is an open-source MATLAB and GNU Octave toolbox for flexible time-frequency analysis of human brain electrophysiological fields recorded using EEG, MEG, and ECoG.

<img src="./nf_logo.png" width="200" height="200">

Time-frequency (TF) analysis is a vital tool for interpreting brain electrophysiological data including electroencephalography (EEG) and magnetoencephalography (MEG), but insights offered by TF analysis are tempered by practical challenges and inconsistencies in the application of these methods. For one example, there are many different algorithms for time-frequency analysis, and each of them has distinct strengths and weaknesses. Existing software packages largely remove the freedom of choice to go between these different transforms because they only include one or at most a few options for TF transformation. NeuroFreq includes a greater variety of time-frequency transformation algorithms than existing toolboxes, and is flexible with the capability to run both linear and quadratic time-frequency transformations.

<img src="./nf_table.png" width="500" height="200">

The NeuroFreq Toolbox is described in the accompanying preprint: https://www.biorxiv.org/content/10.1101/2023.11.01.565154v2. Read the NeuroFreq documentation at: https://neurofreq-public.readthedocs.io/en/latest/index.html. The documentation includes tutorials for common analyses as well as more information on the core functions of NeuroFreq.

## GNU Octave and robust arithmetic

From the NeuroFreq root, run `TF = nf_run('nf_tftransform', EEG, 'method', 'wavelet', 'freqs', [4 8 12]);`. The [Octave compatibility audit](docs/octave/README.md) lists the package requirements, MATLAB-specific calls, substitutions and remaining limits for each analysis.

Select the numerical implementation for one function or an entire pipeline with the `arithmetic` keyword. The default is `'robust'`. Nested NeuroFreq calls inherit the selection and can override it locally. For a paired comparison, supply the same data and analysis settings to both calls.

```matlab
r = nf_run('nf_tftransform', EEG, 'method','stft', 'arithmetic','robust');
s = nf_run('nf_tftransform', EEG, 'method','stft', 'arithmetic','standard');
% With the NF source folders on the path, the same option works directly.
P = hnf_robpinv(A, 'arithmetic','standard');
```

`'method','robust'` in single-trial regression still selects the statistical estimator. Either arithmetic mode can fit it. [Standard formulas and measured costs](docs/arithmetic/conventional-formulas.md).

The [arithmetic audit](docs/arithmetic/README.md) indexes operations by file, function and position. The [arithmetic library](docs/arithmetic/library.md) documents the `hnf_rob*` contracts. The [native performance review](docs/arithmetic/native.md) includes timings, numerical checks and commands to reproduce them.

## Install NeuroFreq in MATLAB

Open the NeuroFreq folder in the MATLAB desktop and run:

```matlab
report = nf_install;
```

The development installer tracks the `development` branch when checking GitHub. An approved update saves the previous tree in a sibling backup. To use the local release manifest and existing dependencies on an offline cluster, run `nf_install('Repository','local','Dependencies','existing','SavePath',false)`.

Installation selects EEGLAB and the redistributable dependency catalog, audits conflicting paths, and calls `nf_init`. Initialization verifies NF source files, prepares the user sandbox, builds eligible NF MEX kernels, and opens the per-machine compute profile. After `s = nf_init();`, `s.resources.settingsFile` identifies the editable settings script. `nf_verify_release()` lists local changes. User edits belong in the directory returned by `nf_sandbox()`.

The profile includes hardware, timings by operation, and local Slurm node and GRES fragments. The compute policy supplies a CPU reference switch independently of `'arithmetic','robust'` and `'arithmetic','standard'`. The C++ MEX gateway can call installed BLAS, FFT, solver and tensor libraries on NVIDIA, AMD, Apple and OpenCL devices. NF qualifies each operation by card, library, precision and workload. See the [vendor-library design and migration notes](docs/deployment/vendor-libraries.md).

Only the top-level NeuroFreq folder needs to stay on the MATLAB path. To run one function with the dependencies you selected, or to run an existing analysis function that contains ordinary `nf_*` calls, use:

```matlab
EEG = nf_run('nf_filter', EEG);
result = nf_run(@my_analysis, EEG);
```

`nf_run` restores the previous MATLAB path when the call returns or throws an error. To add another package to the installer, edit the catalog in [private/nf_catalog.m](private/nf_catalog.m).

# How to cite NeuroFreq
NeuroFreq is currently a preprint, and any and all input is welcome. Until NeuroFreq is published as a peer-reviewed item, please cite the preprint if you have used our software for your data analysis.
