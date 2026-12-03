#!/bin/sh
# Optional --require-device makes the test fail if the Darwin host cannot
# complete an actual SGEMM on at least one Metal/MPS device.
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ "$(uname -s)" = Darwin ]; then
    "${CXX:-clang++}" -std=c++11 -fobjc-arc -fobjc-exceptions "$base/test_mps.cpp" \
        "$base/../../vendor/nf_mps.mm" -framework Foundation -o "$tmp/mps_test"
else
    "${CXX:-c++}" -std=c++11 -Wall -Wextra -Werror "$base/test_mps.cpp" -o "$tmp/mps_test"
fi
"$tmp/mps_test" "$@"
