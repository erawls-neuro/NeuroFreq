# Vendor GPU math gateway · development

NF calls vendor GEMM implementations through a C++ MEX module. MATLAB and Octave share the host interface and use a binary built for their own interpreter and architecture. Each adapter takes contiguous, real, column-major inputs, completes the selected operation and returns a host array. Each call owns its device buffers and synchronizes before returning. The C++ provider interface in `vendor/nf_vendor.hpp` has no MATLAB dependency.

| Adapter | Runtime requirements | Calculation |
|---|---|---|
| cuBLAS | A supported NVIDIA CUDA driver and compatible cuBLAS with its runtime dependencies | Ordinary FP32 or FP64 GEMM on the selected CUDA device |
| rocBLAS | Supported AMD hardware, a compatible HIP runtime and rocBLAS | Ordinary FP32 or FP64 GEMM on the selected HIP device |
| Metal Performance Shaders | macOS with a Metal device supporting MPS matrix multiplication and sufficient working-set headroom | FP32 GEMM using MPS matrix descriptors, including row-stride handling |
| CLBlast | An OpenCL GPU driver/ICD and a compatible CLBlast installation | SGEMM and, when the device advertises the required capability, DGEMM |

These adapters request full input precision. Implementations can differ in accumulation order and rounding. The default profile preserves host GEMM rounding. Device compatibility depends on the installed library, driver, precision, stable device identification and calibration. A FirePro, Tesla or Radeon model name alone cannot establish eligibility. The host continues to supply FFT, convolution, arbitrary axis permutations, decompositions, and signatures outside the implemented GEMM contract. Accelerate supplies host numerical libraries on Apple platforms. Vulkan and persistent device-buffer handles would each require a separate, measured implementation.

Vendor references: [cuBLAS](https://docs.nvidia.com/cuda/cublas/), [rocBLAS](https://rocm.docs.amd.com/projects/rocBLAS/en/latest/), [MPSMatrixMultiplication](https://developer.apple.com/documentation/metalperformanceshaders/mpsmatrixmultiplication), [CLBlast](https://github.com/CNugteren/CLBlast).

## Build and discovery

Run `nf_init` on an installed checkout. NF's native builder records the source and toolchain inputs, compiles the gateway for this interpreter, and validates its cached binary before exposing it to the routing layer. Install a supported MATLAB C++ MEX compiler or the Octave development toolchain. On macOS the MPS adapter also uses the Apple Objective-C++ toolchain and SDK. Make the runtime libraries available in the interpreter process's platform library search paths. Cluster environment modules should be loaded before starting that process.

An absent vendor library can leave that adapter unavailable while other providers and CPU operations work. Probe diagnostics are included with the resource inventory. In-process loading removes the worker executable, temporary array files and per-request subprocess. Drivers and libraries now execute inside the interpreter, so a process-level crash cannot be isolated or retried there. Use the [machine profile guide](../docs/deployment/compute-routing.md) for explicit CPU reference runs, routes, budgets and profile migration.

## Identity and allocations

The gateway obtains device information from each available runtime. A row identifies a provider, its library and the runtime-visible device. The MATLAB resource layer joins board UUIDs or full PCI identities where available and keeps separate calibration evidence for each executable provider. A card visible through cuBLAS and CLBlast can therefore have two sets of timings and a single physical scheduler entry. Reported core counts and current free memory can legitimately be unknown.

Within a supported allocation, the selected backend must verify the visible hardware identity. Full NVIDIA GPU UUIDs are supported. The Linux Slurm ordinal path also requires an independent CUDA driver identity check. The ROCm path requires full supported GPU identifiers. With ambiguous masks or partitions NF can decline accelerator use. CLBlast and Metal currently run on unrestricted hosts only. The node administrator should generate the whole-node Slurm inventory from an unrestricted host login and validate the resulting fragments against the local Slurm configuration.

## Verification

The suites under `native/tests/vendor_*` exercise provider contracts, identity, layout or execution. Synthetic driver libraries establish control-flow behavior. OpenCL CPU-emulation coverage and host layout tests exercise selected arithmetic paths. Qualification for scientific use on a given GPU requires its real vendor library and hardware, reference comparisons, and measurements of complete host-to-host calls. Inspect the local calibration rows and use `nf_compute('plan','mtimes',A,B)` for a particular pair of operands.
