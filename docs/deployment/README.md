# NeuroFreq development deployment

**UNTESTED for production use.** This branch changes installation, initialization and selected compute call sites. Run a representative pipeline against the release used in your study before adopting the branch for analyses. The [audit and validation record](audit.md) identifies the comparisons made, the execution environments and the outstanding hardware tests.

## Install and initialize

Clone the development branch into its own folder. Keep the release you use for ongoing studies separate. Start MATLAB or Octave outside a dependency folder and add the NF root to the path.

```matlab
addpath('/path/to/NeuroFreq-development')
installReport = nf_install();
state = installReport.initialization;
disp(state.resources.settingsFile)
disp(state.resources.snapshotFile)
```

The installer looks for an update on the development branch, selects the EEGLAB installation and optional providers, prepares the dependency depot and calls the first initialization. A site with staged dependencies can use the command below. The report records which capabilities that installation can provide.

```matlab
installReport = nf_install('Repository','local','Dependencies','existing','SavePath',false);
```

`nf_init()` checks the release manifest, source integrity, selected add-ons, sandbox and NF MEX targets for this interpreter and ABI. NF builds eligible missing targets into machine-specific storage. Compilation failures leave individual interpreted fallbacks available. The `vendorMex` report records third-party binaries and build recipes separately. Use `nf_run(@my_pipeline, EEG)` to apply one temporary path and arithmetic policy to a whole analysis. `nf_run` restores the caller's path even on error.

## Path collisions and controlled edits

The installer identifies embedded providers, compares complete directory contents and then individual files. An exact redundant copy inside an installer-owned tree can be moved to `dependencies/redundant` with a restoration journal. Conflicting implementations with different bytes retain their source and are reported or excluded from the active search path. External EEGLAB and dependency installations retain ownership of their own files. Generated state and quarantined providers stay outside the NF analysis path.

```matlab
status = nf_verify_release();
editable = nf_sandbox('setutilities/nf_epoch.m');
% Edit the file named in editable. Then run the copy explicitly.
% TF = nf_sandbox('run','setutilities/nf_epoch.m', ...);
```

A manifest defines the official bytes for the checkout. Initialization reports added, missing and changed files. Dispatch refuses an affected executable source. The sandbox keeps the original path relative to NF so experiments remain identifiable. For a cluster, set `NF_SANDBOX_HOME` and `NF_RESOURCE_CONFIG_HOME` to writable user locations before starting the interpreter. The installed release can then be shared read-only after its installation phase.

## CPU reference and machine calibration

The first initialization creates a snapshot, a heavily commented MATLAB settings script and two Slurm fragments in the machine profile. An existing snapshot retains its original measurements across subsequent launches. Initialization reads the editable policy and refreshes hardware visibility. A new profile can be measured in isolation with `s = nf_init('ConfigDir', '/absolute/new/profile')`. Existing profiles predating a kernel need new measurements before NF can select it automatically. Keep old and new profile directories when comparing machines or drivers.

At the top of the file returned by `state.resources.settingsFile`, set

```matlab
policy.useAccelerators = false;
```

Run `state = nf_init();` to load that edit in the default profile. If you provided a custom ConfigDir, pass that directory again. For a reference run within an initialized session, hold `guard = nf_compute('cpuScope');` and release it with `clear guard`. CPU selection and the scientific `'arithmetic','robust'` or `'arithmetic','standard'` option are independent. Keep arithmetic mode, input data and RNG state fixed when comparing devices. The original host implementation can include its existing NF MEX optimizations. Install with `'Native','off'` for an interpreted NF reference.

| Workload | Worker behavior | Numerical contract |
| --- | --- | --- |
| Dense permutation and inverse permutation | Native byte-copy kernels use dimensions and a stride mapping. The MATLAB/Octave router accepts eligible full single/double arrays, real or complex. | Layout changes preserve each element's bytes, including signed zero and NaN payloads. |
| Dense real matrix multiplication | The worker can compute eligible rectangular or square single/double products. Profiling and the device's precision support gate dispatch. | The default policy uses the original CPU product. Setting `policy.allowNonBitwiseGemm = true` explicitly permits different floating-point accumulation. |
| FFT, filtering, linear solves, statistical fitting and arbitrary vendor kernels | Existing NF and interpreter implementations serve these operations. Some methods already expose MATLAB-specific execution options. The CPU switch governs NF-controlled accelerator routes. | The external worker has no general implementation of these operations in this revision. |

The [routing guide](compute-routing.md) describes how to inspect an allocation before executing it. A scientific caller can use `[B,route] = nf_compute('permute',A,[3 1 2]);` to inspect the selected device and why. Transport, process launch, computation and readback all matter for end-to-end timings. A usable device can reasonably lose every tested workload to the CPU. Out-of-range sizes, absent telemetry or an unqualified backend ordinarily use the CPU. The profile documents the explicit preferred-device override. A retry after worker failure uses the original inputs. There is no cluster-wide speed claim for these kernels.

## GPU discovery and node administration

The standalone C++ worker loads OpenCL, and macOS builds can also use Metal. MATLAB Parallel Computing Toolbox is unnecessary for this worker. A site's supported prebuilt executable can be selected via `NF_RESOURCE_GPU_WORKER` before first initialization. The worker reports what the current driver exposes, and distinguishes unavailable fields from measured zeroes. Device IDs, supported precision and working memory determine eligibility. Vendor core counts are reported only where the provider can support that inference. Metal reports a recommended process working-set allowance separately from physical free VRAM. See the [native protocol and platform details](../../native/README.md).

The 2013 Mac Pro shipped with two AMD FirePro GPUs. Apple lists the Late 2013 Mac Pro among Macs supporting the original Metal. A compatible macOS driver can make those devices candidates for discovery. Each card has its own allocation and memory limits. This branch has no measurements on the D300, D500 or D700. [Mac Pro specifications](https://support.apple.com/en-us/112025) · [Apple Metal support](https://support.apple.com/en-us/102894)

Within Slurm, NF must respect the process allocation. An ambiguous device mask cannot authorize work. To prepare scheduler files, collect inventory on each unrestricted compute node with `tools/admin/nf_collect_node.m`. Inspect `details.ready` alongside both fragments. A partial job or container view can produce diagnostic comments instead of an active node declaration. A cluster administrator chooses site GRES names, reservations and partitions and validates the fragments with the site's Slurm. NF does not install system scheduler files. [Slurm GRES documentation](https://slurm.schedmd.com/gres.html)

## Maintaining the branch

Run the focused scientific and deployment tests, inspect [the declaration inventory](function-audit.csv), and regenerate it with `python3 tools/audit_development.py` after changing function contracts. Build the release manifest as the last packaging operation from a clean staging tree containing only intended release files.

```matlab
root = '/path/to/clean/staged/NeuroFreq';
addpath(root,fullfile(root,'tools'),fullfile(root,'tests'))
nf_make_release_manifest(root);
integrity = nf_verify_release(root);
assert(integrity.ok)
run_nf_deployment_tests(root)
test_nf_deployment_end_to_end(root,true)
```

Regenerating a manifest records the current bytes as official. Use `nf_verify_release` to inspect an installed checkout, and use the sandbox for local edits.
