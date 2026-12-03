#!/bin/sh
# Run from any directory. Paths name a reference checkout and the checkout
# under test. OCTAVE may be an absolute executable or a name in PATH.
set -eu
if [ "$#" -ne 2 ]; then
    echo 'Usage: OCTAVE=octave-cli compare_signal_reference.sh REFERENCE_CHECKOUT CANDIDATE_CHECKOUT' >&2
    exit 2
fi
validation=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
reference=$(CDPATH= cd -- "$1" && pwd)
candidate=$(CDPATH= cd -- "$2" && pwd)
runtime=${OCTAVE:-octave-cli}
scratch=$(mktemp -d "${TMPDIR:-/tmp}/nf-signal-parity.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
trap 'exit 1' HUP INT TERM
# No project path from one run or loaded native module reaches the other.
export NF_VALIDATION_DIR="$validation"
for run in reference candidate; do
    if [ "$run" = reference ]; then root=$reference; else root=$candidate; fi
    NF_SNAPSHOT_ROOT="$root" NF_SNAPSHOT_OUT="$scratch/$run.mat" \
        "$runtime" -qf --eval "cd(getenv('NF_VALIDATION_DIR')); nf_signal_reference(getenv('NF_SNAPSHOT_ROOT'),getenv('NF_SNAPSHOT_OUT'))"
done
NF_REFERENCE_FILE="$scratch/reference.mat" NF_CANDIDATE_FILE="$scratch/candidate.mat" \
    "$runtime" -qf --eval "cd(getenv('NF_VALIDATION_DIR')); nf_signal_reference('',getenv('NF_REFERENCE_FILE'),getenv('NF_CANDIDATE_FILE'))"
