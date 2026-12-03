#!/bin/sh
# Test real CLBlast on PoCL through NF's normal MEX build and public router.
# Linux requires Octave development tools, a C++ compiler, the PoCL ICD and
# libclblast on the loader path. OCTAVE can select a specific interpreter.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
root=$(CDPATH= cd -- "$here/../../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT HUP INT TERM
"${CXX:-c++}" -std=c++11 -O2 "$here/test_amd_telemetry.cpp" -ldl -o "$work/telemetry"
"$work/telemetry"
"${CXX:-c++}" -std=c++11 -O2 "$here/test_pocl_workspace.cpp" -ldl -o "$work/workspace"
"$work/workspace"
export NF_CL_SOURCE="$root" NF_CL_FIXTURE="$work" NF_CL_TESTDIR="$here"
export NF_RESOURCE_CONFIG_HOME="$work/home" NF_SANDBOX_HOME="$work/sandbox"
oct=${OCTAVE:-octave}
"$oct" -qf --eval "addpath(getenv('NF_CL_TESTDIR')); prepare_pocl_fixture(getenv('NF_CL_SOURCE'),getenv('NF_CL_FIXTURE'));"
# The test interpreter starts with no cached helpers from the release checkout.
"$oct" -qf --eval "w=getenv('NF_CL_FIXTURE'); r=fullfile(w,'nf'); addpath(r,fullfile(r,'private'),fullfile(r,'tests'),fullfile(r,'native','tests','vendor_clblast')); p=fullfile(w,'profile'); mkdir(p); nf_vendor_gateway('prepare',r,p,[]); [gateway,key]=nf_vendor_gateway('current'); assert(~isempty(gateway) && ~isempty(key),'Fixture gateway was not built/authorized.'); test_clblast_gateway(gateway,'clblast-test-pocl-cpu'); test_nf_compute_vendor(p,'clblast-test-pocl-cpu');"
