#!/bin/sh
# Link the production gateway to a test ABI implementation, outside the checkout.
# OCTAVE can select a particular Octave development installation.
set -eu
dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
top=$(CDPATH= cd -- "$dir/../../vendor" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
export NF_GATEWAY_PROTOCOL_STAGE="$tmp" NF_GATEWAY_PROTOCOL_SRC="$top" NF_GATEWAY_PROTOCOL_TEST="$dir"
"${OCTAVE:-octave}" -qf --eval "
    cd(getenv('NF_GATEWAY_PROTOCOL_STAGE'));
    src=getenv('NF_GATEWAY_PROTOCOL_SRC'); tests=getenv('NF_GATEWAY_PROTOCOL_TEST'); addpath(tests);
    [report,status]=mkoctfile('--mex','-std=c++11','-o','nf_protocol_fixture', ...
        fullfile(src,'hnf_vendor_gpu_mex.cpp'),fullfile(tests,'protocol_fixture.cpp'));
    assert(status==0,report);
    test_vendor_protocol(@nf_protocol_fixture);
    % Exercise the packed-complex branch used by MATLAB's default NF build.
    [report,status]=mkoctfile('--mex','-R2018a','-std=c++11','-o','nf_protocol_interleaved', ...
        fullfile(src,'hnf_vendor_gpu_mex.cpp'),fullfile(tests,'protocol_fixture.cpp'));
    assert(status==0,report);
    test_vendor_protocol(@nf_protocol_interleaved);
"
