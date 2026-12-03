#!/bin/sh
# Exercise the production OpenCL kernel sources on a CPU-only PoCL installation.
# Only the temporary executable enumerates CPU devices and assigns a fixture UUID.
# Usage: OCTAVE=/absolute/path/to/octave sh tests/test_pocl_compute.sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT HUP INT TERM
src="$base/nf_resource_gpu.cpp"
test "$(grep -c 'GetDeviceIDs(p,4,' "$src")" -eq 2
test "$(grep -c 'if(!c.uuid.empty()) {' "$src")" -eq 1
sed -e 's/GetDeviceIDs(p,4,/GetDeviceIDs(p,2,/g' \
    -e '/if(!c.uuid.empty()) {/i\
            if(c.platform!="Portable Computing Language") continue;\
            c.uuid="12345678-1234-1234-1234-123456789abc";
' "$src" > "$work/pocl.cpp"
"${CXX:-c++}" -std=c++11 -O2 -I"$base" "$work/pocl.cpp" -ldl -o "$work/worker"
export NF_OPENCL_TEST_BIN="$work/worker" NF_OPENCL_TEST_DIR="$base/tests" NF_OPENCL_TEST_ROOT="$(dirname "$base")"
"${OCTAVE:-octave}" --no-gui --quiet --eval \
    "root=getenv('NF_OPENCL_TEST_ROOT'); addpath(root,fullfile(root,'tests'),getenv('NF_OPENCL_TEST_DIR')); device='opencl-uuid-12345678123412341234123456789abc'; binary=getenv('NF_OPENCL_TEST_BIN'); test_compute_arrays(binary,device,true); test_nf_compute_worker(binary,device,true);"
