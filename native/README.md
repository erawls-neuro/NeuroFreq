# Vendor GPU math gateway · development

NF calls installed GPU numerical libraries through one in-process C++ MEX. MATLAB and Octave build their own binary. Device adapters receive ordinary host buffers and expose the operations actually exported by each loaded library. An independent FFT or solver can be available when BLAS is absent. Synchronous host output allows the caller to compare with a reference using the same inputs.

| Numerical family | Runtime libraries |
| --- | --- |
| Matrix products and triangular solves | cuBLAS, rocBLAS, CLBlast, Apple Metal Performance Shaders |
| FFT, inverse FFT, 2-D transforms, vector convolution and analytic signals | cuFFT, hipFFT with rocFFT, clFFT with a matching OpenCL ICD |
| Cholesky and singular values | cuSOLVER, rocSOLVER, and MPS for FP32 Cholesky |
| Permutation | cuTENSOR v2 for eligible N-D tensors and CLBlast OMATCOPY for a matrix transpose |

The [operation matrix](../docs/deployment/vendor-libraries.md) gives precision, shape, workspace, and scientific limits for each route. CLBlast version-dependent solve workspace and cuTENSOR exact layout handling each require additional checks. MPS uses managed buffers on discrete macOS devices; host backing and device working-set guidance both matter. Apple OpenCL can use the IOKit GPU registry identifier to join compatible telemetry. CPU layout remains available for signed zero, NaN payloads and other inputs outside the device contract.

## Build and discovery

Run `nf_init` on an installed checkout. NF's native builder records the source and toolchain inputs, compiles the gateway for this interpreter, and validates its cached binary before exposing it to the routing layer. Install a supported MATLAB C++ MEX compiler or the Octave development toolchain. On macOS the MPS adapter also uses the Apple Objective-C++ toolchain and SDK. Make the runtime libraries available in the interpreter process's platform library search paths. The required library paths must be present before starting the interpreter.

An absent vendor library can leave that adapter unavailable while other providers and CPU operations work. Probe diagnostics are included with the resource inventory. In-process loading removes the worker executable, temporary array files and per-request subprocess. Drivers and libraries now execute inside the interpreter, so a process-level crash cannot be isolated or retried there. Use the [machine profile guide](../docs/deployment/compute-routing.md) for explicit CPU reference runs, routes, budgets and profile migration.

## Identity and allocations

The gateway obtains device information from each available runtime. A row identifies a provider, its library and the runtime-visible device. The MATLAB resource layer joins board UUIDs or full PCI identities where available and keeps separate calibration evidence for each executable provider. A card visible through cuBLAS and CLBlast can therefore have two sets of timings and a single physical device entry. Reported core counts and current free memory can legitimately be unknown.

The selected backend verifies the process-visible hardware identity before creating a context. Complete NVIDIA GPU UUID masks and supported ROCm GPU identifiers can qualify. Ambiguous, numeric or partial masks retain the CPU path. An already loaded runtime must expose exactly the requested identity set. OpenCL and Metal providers require an unrestricted process device set because their driver namespaces cannot verify another runtime's mask.

## Verification

The suites under `native/tests/vendor_*` exercise provider contracts, identity, layout or execution. Synthetic driver libraries establish control-flow behavior. OpenCL CPU-emulation coverage and host layout tests exercise selected arithmetic paths. Qualification for scientific use on a given GPU requires its real vendor library and hardware, reference comparisons, and measurements of complete host-to-host calls. Inspect the local calibration rows and use `nf_compute('plan','mtimes',A,B)` for a particular pair of operands.
