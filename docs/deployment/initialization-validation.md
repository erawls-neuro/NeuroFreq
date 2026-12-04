# Historical installer review

These results describe the historical installer review packet. For the current branch and its in-process vendor BLAS gateway, see the [development audit](audit.md), [provider coverage](vendor-libraries.md), and [machine profile guide](compute-routing.md).

Tested December 3, 2026 on Linux x86-64 with GNU Octave 9.4.0 and 11.3.0. That staged release contained 509 files and used a standalone C++ OpenCL calibrator. The measurements below apply to that revision.

| Area | Evidence |
|---|---|
| Preparing a review copy | Built a clean copy from the source baseline plus the overlay and checked SHA-256 for every listed file. A missing baseline input stopped publication. Public spectral parameterization on a prepared copy reproduced the known curve to an absolute error below 1e-10. |
| Installer | The real installer requested, unpacked, selected and activated all 18 offline fixture archives (EEGLAB and 17 catalog entries). The external network layer supplied local ZIPs. Existing-only installs reused local providers and exposed unavailable entries. |
| Collisions | Real file moves on fixture trees. Covered a bundled EEGLAB, full-directory equality including hidden/data files, individual exact and divergent files, a builtin name, symlinks, external owners, private and namespace context, repeated installs and preservation of indispensable provider files. Rollback restored displaced files on a failed configuration write. Restore refused to overwrite a replacement. |
| Initialization and sandbox | SHA-256 checks found modified, added, missing or linked entries. Edits with preserved timestamp and byte count were detected. Tests ran a personal copy through NF, preserved caller path and folder, and retained edits to the local settings. Removing a selected add-on entry changed its live status independently of official release integrity. |
| MEX execution | Both runtimes compiled 24 C and one C++ kernel, executed a real native calculation, and reused all 25 verified binaries on subsequent initialization. Removing, replacing and corrupting binaries, an incompatible ABI receipt, or a modified source/header exercised repair and refusal paths. Two concurrent interpreters shared one build. |
| Vendor native inventory | An independently compiled vendor-style test MEX was discovered on both runtimes, then explicitly smoke-tested to return 42. Tests detected a foreign extension, missing vendor assets, and selected scopes. Ordinary initialization reports vendor artifacts without executing them. |
| Concurrent initialization | Two independent interpreter processes using different temporary directories attempted to configure the same depot. The second process reported the active owner and obtained the lock after release. Both Octave versions passed. The local filesystem must support file locking and atomic renames. |
| Measurement persistence | New CPU profiles hold 18 measured signatures. Upgrading a previous 12-row profile preserved the original measurement bytes. Two first-use processes shared the same calibration. |
| Retired OpenCL worker | The test host reported zero physical GPUs. A CPU-device test build passed all 12 copy and GEMM cases under PoCL. Synthetic AMD and NVIDIA drivers checked allocation identity and restricted context creation. Current CLBlast and other vendor adapters require their own qualification. |

On Octave 9.4, the installer also completed on a writable staging copy that was then made read-only. A second process verified it could not create a file in the release, created a fresh user profile, built all 25 NF kernels in its user cache and executed a native sum that returned 6.
