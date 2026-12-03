#!/bin/sh
# POSIX shell, invoked through /bin/sh. Input and output limits are supplied
# by the MATLAB adapter. Do not start the command if a time limit cannot be set.
seconds=$1
blocks=$2
outfile=$3
shift 3
ulimit -f "$blocks" || exit 127
if command -v timeout >/dev/null 2>&1; then
    exec timeout -k 1 "$seconds" "$@" >"$outfile" 2>/dev/null
elif command -v gtimeout >/dev/null 2>&1; then
    exec gtimeout -k 1 "$seconds" "$@" >"$outfile" 2>/dev/null
fi
# Darwin includes /usr/bin/perl. The watchdog owns the child process group
# so compiler subprocesses are also terminated on timeout.
if [ -x /usr/bin/perl ]; then
    exec /usr/bin/perl -MPOSIX -e '
        my $seconds = shift; my $pid = fork(); defined $pid or exit 127;
        if (!$pid) {setpgrp(0,0); exec {$ARGV[0]} @ARGV; exit 127;}
        setpgrp($pid,$pid);
        $SIG{ALRM} = sub {kill 9,-$pid; waitpid($pid,0); exit 124;};
        alarm($seconds); waitpid($pid,0); my $s=$?; alarm(0);
        exit(($s & 127) ? (128+($s & 127)) : ($s >> 8));
    ' "$seconds" "$@" >"$outfile" 2>/dev/null
fi
exit 127
