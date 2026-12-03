#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
source_file=${1:-"$here/../../nf_resource_gpu.cpp"}
if ! test -f "$source_file"; then
    echo 'Pass the path to the production native/nf_resource_gpu.cpp as the first argument.' >&2
    exit 2
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
cxx=${CXX:-c++}
"$cxx" -std=c++11 -O2 "$source_file" -ldl -o "$tmp/worker"
"$cxx" -std=c++11 -fPIC -shared "$here/nvidia_opencl_fixture.cpp" -o "$tmp/libOpenCL.so.1"
"$cxx" -std=c++11 -fPIC -shared "$here/nvidia_cuda_fixture.cpp" -o "$tmp/libcuda.so.1"
uuid=00000000-0000-0000-0000-00000000000
run_case() {
    env -i PATH="$PATH" LD_LIBRARY_PATH="$tmp" LOG_CTX="$tmp/contexts" SLURM_JOB_ID=12 "$@" "$tmp/worker" "$cmd"
}
field() { case "$output" in *"$1"*) ;; *) echo "Expected $1 in $output" >&2; exit 1;; esac; }
deny() {
    output=$(run_case "$@")
    field '"status":"restricted"'; field '"devices":[]'
    test ! -s "$tmp/contexts"
}
cmd=probe
output=$(run_case CUDA_VISIBLE_DEVICES=0)
field '"status":"ok"'; field "$uuid"'3"'
case "$output" in *"$uuid"'1"'*|*"$uuid"'2"'*) exit 1;; esac
output=$(run_case CUDA_VISIBLE_DEVICES=1,0 TWO=1)
field '"status":"ok"'; field "$uuid"'3"'; field "$uuid"'1"'
output=$(run_case CUDA_VISIBLE_DEVICES=0 OLDER=1 NO_UUID=1)
field '"status":"ok"'; field '"pciBusId":"0000:03:00.0"'
output=$(run_case CUDA_VISIBLE_DEVICES="GPU-${uuid}2")
field '"status":"ok"'; field "$uuid"'2"'
cmd=bench
deny CUDA_VISIBLE_DEVICES="GPU-${uuid}2,GPU-${uuid}2"
deny CUDA_VISIBLE_DEVICES="GPU-00000000-0000-0000-0000-000000000000"
deny CUDA_VISIBLE_DEVICES=0 BAD=1
deny CUDA_VISIBLE_DEVICES=0 MIG=1
deny CUDA_VISIBLE_DEVICES=1,0
deny CUDA_VISIBLE_DEVICES=0 NO_UUID=1
deny CUDA_VISIBLE_DEVICES=0 NVIDIA_VISIBLE_DEVICES="GPU-${uuid}2"
deny CUDA_VISIBLE_DEVICES=0 ROCR_VISIBLE_DEVICES=0
deny CUDA_VISIBLE_DEVICES=0,
output=$(run_case CUDA_VISIBLE_DEVICES=0)
field '"status":"partial"'
test "$(cat "$tmp/contexts")" = 3
echo "NVIDIA allocation checks passed; only the independently verified GPU reached context creation"
