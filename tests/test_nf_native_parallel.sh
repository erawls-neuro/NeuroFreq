#!/bin/sh
# Usage: sh test_nf_native_parallel.sh /path/to/octave /path/to/overlaid/NeuroFreq
# This fixture uses a disposable NF source tree, real C compiler and profile.
set -eu
octave=$1
repo=$(cd "$2" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
src=phaseamplitudecoupling/hnf_phaseamplitudecoupling
mkdir -p "$work/tree/$src"
cp "$repo/$src/hnf_compsum_mex.c" "$work/tree/$src/"
export NF_NATIVE_TEST_WORK="$work" NF_NATIVE_TEST_REPO="$repo"
cat > "$work/worker.m" <<'MAT'
base=getenv('NF_NATIVE_TEST_WORK'); id=getenv('NF_NATIVE_TEST_JOB');
addpath(fullfile(getenv('NF_NATIVE_TEST_REPO'),'private'),'-begin');
fid=fopen(fullfile(base,['ready-' id]),'w'); assert(fid>=0); fclose(fid);
clock=tic;
while ~isfile(fullfile(base,'start')) && toc(clock)<60, pause(0.025); end
assert(isfile(fullfile(base,'start')));
[r,d,policy]=nf_deploy_native(fullfile(base,'tree'),fullfile(base,'profile'));
assert(r.ready==1,r.targets(1).detail);
addpath(d{1}); assert(hnf_compsum_mex([1;2;3],1)==6);
fid=fopen(fullfile(base,['finished-' id]),'w'); assert(fid>=0);
fprintf(fid,'%d\n%s\n',numel(r.attempted),policy.hnf_compsum_mex); fclose(fid);
MAT
NF_NATIVE_TEST_JOB=1 "$octave" -qf "$work/worker.m" > "$work/1.log" 2>&1 &
one=$!
NF_NATIVE_TEST_JOB=2 "$octave" -qf "$work/worker.m" > "$work/2.log" 2>&1 &
two=$!
for i in $(seq 1 60); do
    if test -f "$work/ready-1" && test -f "$work/ready-2"; then break; fi
    sleep 1
done
touch "$work/start"
if ! wait "$one"; then cat "$work/1.log"; exit 1; fi
if ! wait "$two"; then cat "$work/2.log"; exit 1; fi
count=$(awk 'FNR==1{n+=$1} END{print n}' "$work/finished-1" "$work/finished-2")
test "$count" = 1
test "$(tail -1 "$work/finished-1")" = "$(tail -1 "$work/finished-2")"
echo 'PASS: two simultaneous interpreters, one native build, same verified and executed binary.'
