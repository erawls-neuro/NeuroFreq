# Standalone GPU worker · untested development branch

NF uses a native executable for GPU inventory, calibration and computation. A MATLAB or Octave session can send dense arrays to a selected device without installing a MATLAB GPU toolbox. Other runtimes can implement the same file protocol.

| Provider | Discovery and selection | Production operations |
| --- | --- | --- |
| OpenCL | System ICD with a GPU device, matching host/device byte order and a UUID or complete PCI address. The program loads the OpenCL ABI at runtime. | Bit-preserving record permutation and tiled FP32 matrix multiplication. FP64 multiplication also requires advertised FP64 support. |
| Metal on macOS | Metal framework, device registry ID, known buffer limit and available working-set budget. The worker checks these capabilities individually. | Bit-preserving record permutation, including complex FP64 records, and tiled real FP32 matrix multiplication. |
| MATLAB / Octave CPU | The NF adapter calls the original host operation for a CPU reference or fallback. | Original operation and input types, including signatures outside the worker ABI. |

One machine may expose the same card through OpenCL and Metal. The execution ID identifies the provider as well as the device. Performance and precision qualification apply separately to each provider. Apple lists the late-2013 Mac Pro among the machines that support the original Metal API. Executing this implementation also requires a compatible SDK/build, macOS 10.14 or later for the buffer-limit query, and a passing local calibration. The FirePro variants in that machine have not been exercised in development. [Apple hardware support](https://support.apple.com/en-us/102894) · [Metal device identity](https://developer.apple.com/documentation/metal/mtldevice/registryid) · [Metal buffer limits](https://developer.apple.com/documentation/metal/mtldevice/maxbufferlength).

## Building

Run from this directory. A GPU and its driver can be installed separately from the build toolchain. CMake 3.16 or later can configure the platform build with `cmake -S . -B /path/to/build -DCMAKE_BUILD_TYPE=Release`, then `cmake --build /path/to/build --config Release`. Use a directory outside the checkout for a local build. A single-configuration generator places the executable in that directory. Visual Studio places it under the selected configuration.

```sh
# Linux, standalone C++11 compiler and the dynamic library loader
c++ -O2 -std=c++11 nf_resource_gpu.cpp -ldl -o nf_resource_gpu

# macOS, Apple Clang with the Metal and Foundation SDK frameworks
clang++ -O2 -std=c++11 -DNF_HAVE_METAL=1 -fobjc-arc \
  nf_resource_gpu.cpp nf_compute_metal.mm -framework Foundation -framework Metal \
  -o nf_resource_gpu

# Windows, Visual Studio developer command prompt
cl /O2 /EHsc nf_resource_gpu.cpp /Fe:nf_resource_gpu.exe
```

An OpenCL-only macOS build uses `c++ -O2 -std=c++11 nf_resource_gpu.cpp -o nf_resource_gpu` or the CMake option `-DNF_ENABLE_METAL=OFF`. The shared header `nf_compute_protocol.hpp` belongs alongside the sources. Keep the selected worker path and its executable contents stable between calibration and use.

## Calling the worker

```text
nf_resource_gpu probe [--device ID]
nf_resource_gpu free [--device ID]
nf_resource_gpu bench [--device ID]
nf_resource_gpu execute --device ID permute WIDTH DIMS ORDER INPUT OUTPUT
nf_resource_gpu execute --device ID gemm single|double M N K A B OUTPUT
```

All commands emit a JSON receipt on standard output with schemaVersion, status, message, devices and measurements. Use the exact ID from a successful probe. For execute, require exit code zero, status `ok`, the selected device in the receipt, and the exact expected output file size. A missing driver, an unverified scheduler allocation, an unsupported operation or a failed allocation can prevent work. NF bounds the subprocess execution time and keeps the original inputs available for a CPU retry.

- **Permute** interprets DIMS as the original shape and ORDER as the one-based list of source axes in output order, matching MATLAB `permute(A,order)`. Each argument is comma-separated, for example `2,3,5` and `3,1,2`. The output then has dimensions 5 by 2 by 3. Width accepts 1, 2, 4, 8 or 16 bytes per complete element. The native ABI moves arbitrary dense fixed-width records. The public NF adapter currently routes single/double real and complex arrays. Identity order copies into a separate output buffer. [MATLAB axis convention](https://www.mathworks.com/help/matlab/ref/double.permute.html).
- **GEMM** accepts real A with size M by K, real B with size K by N, and computes C with size M by N. Inputs, accumulator and output use the declared precision. The kernels cooperatively load 8 by 8 tiles and guard partial tiles. GPU floating-point contraction, denormal handling and accumulation order can differ from the host BLAS. NF leaves `policy.allowNonBitwiseGemm = false` by default. An explicit direct CLI invocation requests the native kernel with its documented precision contract.
- **Binary files** contain column-major, contiguous records in host byte order, with no headers or padding. Complex arrays use real then imaginary values for each element. For a given element width, permutation preserves every source bit, including signed zeros, subnormals and NaN payloads. There are 1–16 explicit axes, all extents are positive integers, and each buffer is at most 4,294,967,295 bytes, subject to smaller device limits. Empty, sparse, unusual-layout and larger host arrays use the host fallback where applicable.
- **Lifecycle** uses a unique local directory for each request. Finish writing inputs before launching the worker. OUTPUT must be a new path. Exact input lengths and checked products protect against inconsistent metadata. Wait for the success receipt before reading the file. Remove all request files on success, error or timeout.

## Routing, parity and timings

`nf_compute('permute',A,order)`, `nf_compute('ipermute',A,order)` and `nf_compute('mtimes',A,B)` are the MATLAB/Octave entry points. The local config's `policy.useAccelerators = false` requests CPU reference execution. The arithmetic option `'arithmetic','robust'` or `'arithmetic','standard'` controls numerical handling in routines that expose it. Changing the device policy preserves that arithmetic choice.

NF's startup calibration exercises the **production execute path** using known arrays and the host's reference operation. It records per-device, per-operation correctness, layout, dtype, size and elapsed time. Measurements include subprocess launch, binary packing, file transfers, kernel setup and readback. NF adds its measured discovery/worker-identity cost when estimating dispatch time. It checks the live allocation, worker and driver, host memory and device budget again when selecting a provider. Outside a supported and qualified range, CPU execution is expected. A qualifying device alone does not imply a speedup. See the [deployment guide](../docs/deployment/README.md).

## Device identity, memory and Slurm

OpenCL GPU IDs prefer a hardware UUID, then a full PCI domain/bus/device/function address. PCI addresses can change after hardware relocation. Model/enumeration IDs allow advisory inventory and legacy benchmark samples. Production requests require a stronger identity. Metal registry IDs identify the same device across processes. Consumers should use a fresh profile after hardware or driver changes. Missing information is JSON null. OpenCL compute units are driver-reported. A compute unit need not equal a scalar core.

`free` refreshes the same inventory as `probe`. OpenCL global memory and maximum allocation are capacities. NF can join independently identified operating-system telemetry for current free memory. Metal reports its recommended working-set ceiling less the current Metal allocation in `recommendedAvailableBytes`, separately from free VRAM. Allocation can still fail under contention. For managed Metal buffers NF publishes CPU modifications before GPU execution and synchronizes the result to CPU memory after completion. [Metal resource storage modes](https://developer.apple.com/documentation/metal/setting-resource-storage-modes) · [Metal working-set recommendation](https://developer.apple.com/documentation/metal/mtldevice/recommendedmaxworkingsetsize) · [OpenCL 1.2 specification](https://registry.khronos.org/OpenCL/specs/opencl-1.2.pdf).

The worker declines unverified scheduler and device masks. Under Slurm it accepts a complete NVIDIA GPU UUID list in `CUDA_VISIBLE_DEVICES` only after an independent OpenCL device-UUID match on every allocated card. For numeric visibility masks it uses the CUDA Driver's view **inside the job step**, then joins its hardware UUIDs to the OpenCL devices. A complete PCI address match is also permitted on pre-Ampere CUDA devices, where MIG does not exist. MIG strings, incomplete masks, failed identity resolution, conflicting masks, and unmatched cards produce an empty restricted result. The lookup inspects device enumeration metadata. It allocates GPU buffers and submits work only after filtering. An unrestricted container reporting only `NVIDIA_VISIBLE_DEVICES=all` can see whatever devices its runtime exposes. This is an inventory of the process view.

On Linux Slurm nodes with AMD Instinct MI100 or MI200 GPUs, the worker also accepts a ROCr-only mask with full `GPU-` plus 16-hex-digit identifiers in `ROCR_VISIBLE_DEVICES`. It loads the installed ROCr runtime, checks the entire visible GPU agent UUID set and its ASIC names, then requires a unique full PCI domain, bus, device and function match for each allocated GPU through the OpenCL `cl_khr_pci_bus_info` extension. AMD GPUs with partition-capable or unknown architectures, missing PCI domains, duplicate identities, overlapping vendor masks and positional ROCr IDs are declined. A HIP/GPU ordinal, an AMD mask shortened to its suffix, and a guessed PCI domain cannot identify an allocated card. For these positively matched cards, `freeBytes` is a fresh sample of the selected ROCr agent’s available global-pool memory, when available and within the independently reported device total.

Metal has no verified Slurm device-identity join in this implementation. A restricted process never allocates or submits Metal work. NF can use the CPU or a separately verified OpenCL allocation.

## Legacy calibration fixtures

`bench` retains the historical warm OpenCL tests for previously collected profiles. Metal production performance is measured through `execute` as described above. The legacy measurements have the following definitions.

| Operation | Size `n` | Inputs and checks |
|---|---|---|
| `copy` | 4,096, 65,536, and 1,048,576 scalar elements | Upload A, copy A to a second device buffer with `clEnqueueCopyBuffer`, and download. Every host output byte must match. Includes signed zeros, infinities, subnormals and a NaN payload. |
| `gemm` | 32, 96, and 256, side of square matrices | Upload native-type A/B, run the historical square calibration kernel and download C. Both operands and the accumulator use the declared precision. Every element must equal the independently computed CPU result for these fixtures. |

The dense inputs use zero-based column-major index k with A[k] = ((17k+3) mod 31 − 15)/16 and B[k] = ((29k+7) mod 37 − 18)/16. Their products and complete sums are exactly representable in FP32 and FP64 at the measured sizes. Both buffer-copy widths run on each available GPU. Double-precision GEMM requires positive evidence of FP64 arithmetic support. GEMM uses a portable kernel whose timing describes that implementation at the listed sizes. The fixture does not establish bitwise equivalence of a vendor BLAS routine or an arbitrary scientific calculation.

`seconds` is the median host wall time of five runs following one warm-up. It includes host-to-device transfer, dispatch and blocking device-to-host read. Allocation, OpenCL program creation/build, output poisoning, and correctness checks lie outside the timed interval. All six outputs are checked. Failure or insufficient clock resolution produces a null timing and diagnostic. Repeated execution on real GPU hardware is required to characterize a deployment.

## Checking a deployment

- On Linux run `sh tests/test_amd_identity.sh` and `sh tests/nvidia/test_nvidia_identity.sh`. These synthetic Slurm and driver cases observe which device receives a context request.
- With a real PoCL CPU installation, a C++ compiler and Octave available, run `sh tests/test_pocl_compute.sh`. Optional `OCTAVE` and `CXX` variables select the executables. A temporary test binary changes the inventory filter to PoCL CPU and assigns a fixture UUID. The kernel source, buffer operations, addressing and file protocol remain the production implementations. The tests compare with host PERMUTE and MTIMES results, including rectangular products, partial tiles, NaN payloads and failure cases. The adapter suite also exercises public NF routing and fallback.
- On physical hardware, add `native/tests` to the MATLAB/Octave path and call `test_compute_arrays('/absolute/path/to/nf_resource_gpu','DEVICE_ID',hasFP64)`. Set hasFP64 true only for a provider supporting double GEMM. Repeat for each eligible OpenCL or Metal target. These checks exercise explicit device computation even when automatic timing correctly favors CPU.

The worker built on Linux with CMake 3.31 and cross-compiled to Windows x64 with MinGW-w64. The development checks exercised Linux production discovery, the synthetic allocation tests and the real OpenCL kernels using a CPU driver with Octave 9 and 11. Device performance, native MATLAB execution, Windows and Apple Metal runtime behavior still need tests on their respective hosts.
