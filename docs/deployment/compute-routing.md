# Running NF with a machine profile

Run `nf_init` at the start of a session. `nf_run` also initializes the active profile. Direct scientific calls use host arithmetic until a profile is active. Inspect the editable policy, physical boards, callable library/device endpoints and timing evidence:

```matlab
c = nf_resources('current');
disp(c.settingsFile)
disp(c.vendorGatewayStatus)
disp(c.liveInventory.gpus)
disp(c.liveInventory.providers)
disp(c.calibration.dispatch)
```

Set `policy.useAccelerators = false` near the top of `nf_local_config.m` and reinitialize to pin NF to CPU. A caller can temporarily force CPU with `guard = nf_compute('cpuScope')`. Clear the guard to restore the surrounding policy. The scientific choice `'arithmetic','robust'` or `'arithmetic','standard'` is independent of execution hardware.

## Eligible operations

The two rounding settings both default to false. Set `policy.allowNonBitwiseGemm = true` to permit real or complex matrix products. Set `policy.allowNonBitwiseOperations = true` to permit other rounded operations. Each still requires its own passing accuracy tests, end-to-end speed advantage and sufficient current headroom. A byte-exact permutation may qualify with both rounding settings false. Set `policy.useAccelerators = false` to keep that permutation on the host as well.

The dispatcher handles dense matrix products, forward and inverse 1-D and 2-D Fourier transforms, vector convolution, analytic signals, real Cholesky factors, triangular solves, singular values and selected axis permutations. Accepted signatures vary by library. NF gathers explicit MATLAB GPU inputs in its host-facing compute and time–frequency interfaces. A planned GPU preference cannot force an unqualified execution. [Provider and operation coverage](vendor-libraries.md)

## Inspecting a decision

```matlab
A = single(ones(256,256));
B = single(eye(256));
decision = nf_compute('plan','mtimes',A,B);
[C,actual] = nf_compute('mtimes',A,B);
disp(decision)
disp(actual)
```

The planning call checks current eligibility. The execution call checks again and reports the provider actually used. An unsupported signature, insufficient headroom, stale library fingerprint, or controlled runtime error uses the original host calculation. An in-process native crash is outside this error-handling boundary.

At first use the profile compares complete synchronous vendor calls with host reference calculations at several square and rectangular shapes, including wide products and long dot products. A mantissa probe detects reduced input precision. Signed, non-dyadic fixtures check both elementwise error and the relative norm of the residual against CPU. Timings include data transfers and return to the interpreter. Selection includes the observed cost of checking the verified gateway, reading live resource limits and scoring providers. Inspect `c.calibration.routingSeconds` for these overheads. Calibration samples describe that machine, interpreter, installed libraries and allocation under the load at measurement. `policy.preferredDevice` can narrow the choice to a supported ID. It still requires qualifying measurements and a predicted improvement over CPU. Use `policy.disabledDevices` to exclude a provider or an identified board.

For larger or differently shaped jobs, add the exact dimensions to the editable settings file. For instance, `policy.extraGemmShapes = [64 8192 64; 2048 2048 2048];` adds two benchmarks. Each row is `[M N K]` for `(M-by-K)*(K-by-N)`. NF checks current headroom before allocating a fixture, then compares repeated CPU and vendor GEMMs in each supported precision. Large jobs can materially increase calibration time. Each added shape qualifies its own dimensions.

For example, 64 channels by 2,048 samples by 40 trials, transformed along samples, gives 2,560 transforms with stride 64. The four FFT columns specify requested length, batch count, stride in the input array, and input length. Padding or truncation can make the two lengths differ. Time the shape the algorithm really passes to the dispatcher. An internal wavelet loop can pass one transform at a time even when the original dataset has many channels.

```matlab
% Add these assignments to the file identified by c.settingsFile.
policy.allowNonBitwiseOperations = true;
policy.extraFftShapes = [2048 2560 64 2048];
policy.extraConvShapes = [4096 257];      % input and filter lengths
policy.extraCholSizes = 64;              % covariance dimension
policy.extraTrsmShapes = [64 512];       % factor dimension, RHS count
policy.extraSvdShapes = [64 512];        % rows, columns
policy.extraPermuteCases = {[64 512 80], [2 1 3]};
```

```matlab
c = nf_resources('recalibrate');
X = randn(64,2048,40,'single');
plan = nf_compute('plan','fft',X,[],2);
[Y,actual] = nf_compute('fft',X,[],2);
disp(actual)
```

Forward, inverse, one- and two-dimensional transforms, convolution modes and triangular orientation have independent measurements. The extended operations require an exact workload signature. Raw FFT timings alone cannot authorize a Hilbert transform or convolution. Measurements include marshaling, layout changes and transfers. Local case lists can make first-use calibration expensive; dimensions above live memory allowances are skipped.

Use `nf_resources('recalibrate')` to replace stale measurements for the active profile, or specify `'ConfigDir',absoluteDirectory`. Existing editable policy survives recalibration. A profile with only historical standalone-worker timings supplies no vendor-MEX execution evidence. When calibrating under Slurm, use the intended task, GPU visibility and thread allocation. Use a separate profile directory for materially different allocations:

```matlab
r = nf_init('ConfigDir',absoluteDirectory);
nf_resources('recalibrate','ConfigDir',absoluteDirectory);
```

Physical GPU records support scheduler inventory. Each callable provider has a separate record for the local ranker, even if multiple libraries refer to the same board. Unverified identities, live memory limits or incomplete visibility can prevent routing or generation of a whole-node GRES entry. See the [native interface](../../native/README.md) and [deployment guide](README.md) for the supported providers and cluster setup.
