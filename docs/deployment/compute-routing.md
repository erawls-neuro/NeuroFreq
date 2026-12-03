# Running NF with a machine profile

Run `nf_init` at the start of the interpreter session. `nf_run` also initializes the active profile. An uninitialized direct function call uses the CPU reference. To see the editable startup script and the measurements used for dispatch, run

```matlab
c = nf_resources('current');
disp(c.settingsFile)
disp(c.liveInventory.gpus)
disp(c.calibration.dispatch)
```

The master switch near the top of `nf_local_config.m` is `policy.useAccelerators`. Set it to `false` for a CPU reference run, then reinitialize. With the switch enabled, external routing depends on measured numerical agreement, timings and current resources. A caller can also create a temporary CPU scope with `guard = nf_compute('cpuScope')`. Clearing the guard restores the surrounding policy.

## Which operations can move

| Operation on host arrays | External worker | Numerical contract |
|---|---|---|
| `permute` and `ipermute` of real or complex single/double arrays | OpenCL or Metal, through rank 16 | Moves the complete bytes of each element. No reordering of arithmetic or precision conversion. |
| Dense real `single` matrix product | OpenCL or Metal | Requires the separate `policy.allowNonBitwiseGemm = true` opt-in. Different summation order can change floating-point results. |
| Dense real `double` matrix product | OpenCL on an FP64-capable device | Same opt-in. The worker uses FP64 operands and accumulation. |
| Other operations and unsupported signatures | Original interpreter path | Uses the operation's existing arithmetic and provider behavior. |

The `'arithmetic','robust'` or `'arithmetic','standard'` choice remains independent of both switches. For host inputs, identity permutations, scalar products, sparse or mixed-class inputs use their existing implementations. A failed worker invocation discards its partial output. NF retries the original operation on the original host inputs. MATLAB routines accepting explicitly resident `gpuArray` inputs can retain their legacy backend when the master switch is enabled.

## Inspecting a decision

```matlab
A = ones(64,64,16,'single');
decision = nf_compute('plan','permute',A,[2 1 3]);
[B,actual] = nf_compute('permute',A,[2 1 3]);
disp(decision)
disp(actual)
```

The planning call uses the current live allocation for eligible jobs. The execution call repeats that check and reports the provider that completed the job. `nf_resource_select` separately reports estimates from the older warm benchmark fixtures.

On profile creation, NF compares complete external calls against CPU references for contiguous-block and strided permutations and square and rectangular matrix products. The device timing includes temporary file I/O, startup, host/device transfers, return to MATLAB or Octave and an estimate of the live-probe cost. Each row stores the original shape and precision. Automatic selection compares timings within the measured range for the same operation, layout family, complexity and precision. Shapes within a family can perform differently. The portable kernel ABI limits each individual input or output buffer to 4 GiB minus one byte. Published timings depend on current system load.

To explicitly select a measured device, set `policy.preferredDevice` to its reported execution-provider ID and reinitialize. This can select slower or unmeasured sizes. It still requires a successful matching fixture, unchanged worker/driver/host settings, sufficient current memory and permission to use the device in this allocation. With no verifiable device headroom, NF falls back to CPU. For Metal, the driver can provide a recommended working-set allowance. NF also checks the operating system's available host memory and the maximum single device allocation. An allocation can fail between inspection and execution.

Existing profiles retain their settings and original snapshot. A profile created before production calibration has no external execution evidence. To create a fresh profile without overwriting the original, call `nf_resources('ConfigDir',absoluteNewDirectory)`. To use an explicit profile for later `nf_run` calls in this session, select it with `nf_init('ConfigDir',absoluteNewDirectory)`. An explicit `nf_init()` selects the default profile again. The first initialization benchmarks resources visible in that allocation. Later starts reuse their results.
