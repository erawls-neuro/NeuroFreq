#!/bin/sh
# Reproduce the ROCr/OpenCL identity checks without requiring hardware.
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
cxx=${CXX:-c++}
"$cxx" -std=c++11 -O2 "$base/nf_resource_gpu.cpp" -ldl -o "$tmp/worker"
"$cxx" -std=c++11 -fPIC -shared "$base/tests/amd_identity_fixture.cpp" -o "$tmp/libOpenCL.so.1"
"$cxx" -std=c++11 -fPIC -shared -DNF_TEST_HSA "$base/tests/amd_identity_fixture.cpp" -o "$tmp/libhsa-runtime64.so.1"
first=GPU-0000000000000001
third=GPU-0000000000000003
run_case() {
    # Isolate the emulated worker from the caller's scheduler and driver environment.
    env -i PATH="$PATH" LD_LIBRARY_PATH="$tmp" NF_CONTEXT_LOG="$tmp/contexts" "$@" "$tmp/worker" "$command"
}
expect_field() { case "$output" in *"$1"*) ;; *) echo "Expected $1 in $output" >&2; exit 1;; esac; }
expect_deny() {
    output=$(run_case "$@")
    expect_field '"status":"restricted"'
    expect_field '"devices":[]'
    test ! -s "$tmp/contexts"
}
command=probe
output=$(run_case SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third")
expect_field '"status":"ok"'
expect_field '"pciBusId":"0007:03:00.0"'
expect_field '"architecture":"gfx90a"'
expect_field '"freeBytes":6000'
case "$output" in *0007:02:00.0*|*0007:01:00.0*) exit 1;; esac
output=$(run_case SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third,$first" NF_TWO_HSA=1)
expect_field '"status":"ok"'
expect_field '"rocrUuid":"gpu-0000000000000001"'
expect_field '"rocrUuid":"gpu-0000000000000003"'
output=$(run_case SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" NF_BAD_FREE=1)
expect_field '"status":"ok"'
expect_field '"freeBytes":null'
command=bench
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES=0
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third,0"
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third,$third"
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$first"
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" CUDA_VISIBLE_DEVICES=0
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" NF_PARTITIONED=1
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" NF_NO_PCI=1
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" NF_DUPLICATE_PCI=1
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" NF_DOMAIN_MISMATCH=1
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" NF_WRONG_VENDOR=1
expect_deny SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third" NF_TWO_HSA=1
output=$(run_case SLURM_JOB_ID=123 ROCR_VISIBLE_DEVICES="$third")
expect_field '"status":"partial"'
test "$(cat "$tmp/contexts")" = 3
echo "AMD identity checks passed; only the allocated device reached OpenCL context creation"
