#!/bin/sh
# Use clFFT 2.x and a PoCL ICD. Set OCTAVE to include the normal MEX build,
# precision/shape qualification, and public FFT/conv/Morlet routing tests.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
root=$(CDPATH= cd -- "$here/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT HUP INT TERM
"${CXX:-c++}" -std=c++11 -O2 "$here/test_pocl_fft.cpp" -ldl -o "$work/fft"
"$work/fft"
if [ -n "${OCTAVE:-}" ]; then
    export NF_CL_SOURCE="$root" NF_CL_FIXTURE="$work"
    export NF_RESOURCE_CONFIG_HOME="$work/home" NF_SANDBOX_HOME="$work/sandbox"
    "$OCTAVE" -qf --eval "r=getenv('NF_CL_SOURCE'); addpath(fullfile(r,'native','tests','vendor_clblast')); prepare_pocl_fixture(r,getenv('NF_CL_FIXTURE'));"
    "$OCTAVE" -qf --eval "w=getenv('NF_CL_FIXTURE'); r=fullfile(w,'nf'); addpath(fullfile(r,'native','tests','vendor_clfft')); check_pocl_operations(r,fullfile(w,'profile'));"
fi
