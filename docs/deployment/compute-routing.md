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

The vendor MEX accepts dense, real, nonempty, same-class `single` or `double` matrix products. Metal Performance Shaders accepts `single` only. cuBLAS, rocBLAS and CLBlast require evidence of FP64 support to use DGEMM. Set `policy.allowNonBitwiseGemm = true` and reinitialize to allow floating-point rounding differences from the CPU's BLAS. NF requests ordinary FP32/FP64 precision. The calibration can detect substantial loss of precision; it cannot establish bitwise identity or application-level scientific agreement for every input.

Exact axis rearrangements, FFTs, complex products, scalar operations and sparse inputs continue to use the original host operations. Legacy MATLAB `gpuArray` inputs to NF's transform and compute entry points are gathered to host memory. The `ExecutionEnvironment` argument on the CPM and Morlet paths still accepts `'gpu'`; their reductions and FFTs currently execute on CPU. NF also selects the CPU path for managed third-party ASR and GEDAI calls. No MATLAB GPU toolbox is required to use a vendor GEMM.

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

Use `nf_resources('recalibrate')` to replace stale measurements for the active profile, or specify `'ConfigDir',absoluteDirectory`. Existing editable policy survives recalibration. A profile with only historical standalone-worker timings supplies no vendor-MEX execution evidence. When calibrating under Slurm, use the intended task, GPU visibility and thread allocation. Use a separate profile directory for materially different allocations:

```matlab
r = nf_init('ConfigDir',absoluteDirectory);
nf_resources('recalibrate','ConfigDir',absoluteDirectory);
```

Physical GPU records support scheduler inventory. Each callable provider has a separate record for the local ranker, even if multiple libraries refer to the same board. Unverified identities, live memory limits or incomplete visibility can prevent routing or generation of a whole-node GRES entry. See the [native interface](../../native/README.md) and [deployment guide](README.md) for the supported providers and cluster setup.
