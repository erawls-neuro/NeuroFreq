#!/bin/sh
# Linux CPU-only tests for cuTENSOR v2 descriptor construction, data layout,
# exceptional FP values, allocation limits, and device-visibility restrictions.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
native=$(CDPATH= cd -- "$here/../.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
cxx=${CXX:-c++}
"$cxx" -std=c++11 -O2 -fPIC -shared "$here/fixture.cpp" -o "$tmp/libcutensor.so.2"
"$cxx" -std=c++11 -O2 -fPIC -shared "$native/tests/vendor_cuda_hip/mock.cpp" -o "$tmp/libcuda.so.1"
"$cxx" -std=c++11 -O2 -Wall -Wextra -Werror "$here/test.cpp" "$native/vendor/nf_cutensor.cpp" -ldl -o "$tmp/check"
env -i PATH="$PATH" LD_LIBRARY_PATH="$tmp" "$tmp/check"
echo 'PASS cuTENSOR v2 descriptor, 4-D single/double, exact input and budget/visibility guards (simulated libraries).'
# Request the public-router test on a release export that has its manifest.
if [ -n "${OCTAVE:-}" ]; then
    NF_TENSOR_ROOT=$(CDPATH= cd -- "$native/.." && pwd)
    export NF_TENSOR_ROOT NF_TENSOR_PROFILE="$tmp/profile" NF_TEST_ONE=1
    export NF_RESOURCE_CONFIG_HOME="$tmp/home" NF_SANDBOX_HOME="$tmp/sandbox"
    export LD_LIBRARY_PATH="$tmp${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    "$OCTAVE" -qf --eval "addpath(fullfile(getenv('NF_TENSOR_ROOT'),'native','tests','vendor_cutensor'));test_tensor_routing();"
fi
