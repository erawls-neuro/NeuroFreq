#!/bin/sh
# Linux ABI fixtures for both vendors. All test driver names stay in a child process.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
native=$(CDPATH= cd -- "$here/../.." && pwd)
s=$(mktemp -d); trap 'rm -rf "$s"' EXIT HUP INT TERM
cxx=${CXX:-c++}
"$cxx" -std=c++11 -Wall -Wextra -Werror -fPIC -shared "$native/tests/vendor_cuda_hip/mock.cpp" -o "$s/libnf_test_driver.so"
"$cxx" -std=c++11 -Wall -Wextra -Werror -fPIC -shared "$here/fixture.cpp" -L"$s" -Wl,--no-as-needed -lnf_test_driver -l:liblapack.so.3 -o "$s/libnf_test_solver.so"
ln -s libnf_test_driver.so "$s/libcuda.so.1"
for f in libcusolver.so.12 librocsolver.so.0 libcublas.so.13 librocblas.so.5; do ln -s libnf_test_solver.so "$s/$f"; done
"$cxx" -std=c++11 -O2 -Wall -Wextra -Werror -I"$native/vendor" "$here/test.cpp" "$native/vendor/nf_cuda_hip.cpp" "$native/vendor/nf_vendor_solver.cpp" -ldl -o "$s/test"
env -i PATH="$PATH" LD_LIBRARY_PATH="$s" "$s/test"
if [ -n "${OCTAVE:-}" ]; then
    # A separately compiled interpreter-specific, production gateway is supplied
    # by its verified build generation. Fail if that module cannot be loaded.
    : "${NF_SOLVER_MEX_DIR:?set to the built production gateway directory}"
    env -i PATH="$PATH" HOME="$s" LD_LIBRARY_PATH="$s" NF_SOLVER_MEX_DIR="$NF_SOLVER_MEX_DIR" NF_SOLVER_TEST="$here" \
        "$OCTAVE" -qf --eval "addpath(getenv('NF_SOLVER_MEX_DIR'),getenv('NF_SOLVER_TEST')); test_solver_gateway();"
fi
