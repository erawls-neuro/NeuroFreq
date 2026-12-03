#!/bin/sh
# Run from Linux/macOS with a Java-enabled Octave.
# Usage: sh test_nf_deployment_lock.sh /path/to/complete/NF /path/to/octave
set -eu
release=${1:?Pass the complete NF review release}
interpreter=${2:-octave}
NF_LOCK_SRC=$(cd "$release" && pwd)
NF_LOCK_WORK=$(mktemp -d)
export NF_LOCK_SRC NF_LOCK_WORK
owner=
cleanup() {
    if test -n "$owner"; then kill "$owner" 2>/dev/null || true; wait "$owner" 2>/dev/null || true; fi
    rm -rf "$NF_LOCK_WORK"
}
trap cleanup EXIT
mkdir -p "$NF_LOCK_WORK/release/dependencies" "$NF_LOCK_WORK/first" "$NF_LOCK_WORK/second"
base="addpath(fullfile(getenv('NF_LOCK_SRC'),'private')); w=getenv('NF_LOCK_WORK'); r=fullfile(w,'release');"
TMPDIR="$NF_LOCK_WORK/first" "$interpreter" -qf --eval "$base g=nf_deploy_install_lock(r); f=fopen(fullfile(w,'ready'),'w'); fclose(f); t=tic; while ~isfile(fullfile(w,'stop')) && toc(t)<40, pause(.05); end" >"$NF_LOCK_WORK/owner.log" 2>&1 &
owner=$!
i=0
while ! test -f "$NF_LOCK_WORK/ready"; do
    if ! kill -0 "$owner" 2>/dev/null || test "$i" -ge 200; then cat "$NF_LOCK_WORK/owner.log"; exit 1; fi
    sleep .1; i=$((i+1))
done
TMPDIR="$NF_LOCK_WORK/second" "$interpreter" -qf --eval "$base id=''; try, g=nf_deploy_install_lock(r); catch problem, id=problem.identifier; end; assert(strcmp(id,'NeuroFreq:InstallerBusy'));"
touch "$NF_LOCK_WORK/stop"
wait "$owner"; owner=
TMPDIR="$NF_LOCK_WORK/second" "$interpreter" -qf --eval "$base g=nf_deploy_install_lock(r); clear g;"
echo 'PASS shared deployment lock across two interpreters with distinct temporary directories'
