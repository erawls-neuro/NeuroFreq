#!/bin/sh
# Linux regression. GPU runtimes can register process-global LLVM options
# whose registration outlives a shared object's ordinary dlclose() lifetime.
set -eu
case "$(uname -s)" in Linux) ;; *) echo 'SKIP Linux ELF loader fixture'; exit 0;; esac
base=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT HUP INT TERM
cat > "$work/library.cpp" <<'CPP'
#include <cstdlib>
struct Registration {
    Registration() {
        if (std::getenv("NF_TEST_VENDOR_DSO_REGISTERED")) std::abort();
        setenv("NF_TEST_VENDOR_DSO_REGISTERED","yes",1);
    }
};
static Registration registration;
extern "C" int nf_fixture_api() {return 42;}
CPP
cat > "$work/reload.cpp" <<'CPP'
#include "nf_dynlib.hpp"
#include <cstdlib>
#include <cstdio>
int main(int argc,char** argv) {
    if(argc!=3) return 1;
    unsetenv("NF_TEST_VENDOR_DSO_REGISTERED");
    for(int n=0;n<12;n++) {
        nfvendor::Library lib({argv[1]});
        auto fn=lib.get<int(*)()>("nf_fixture_api");
        if(!lib || !fn || fn()!=42 || lib.identity("nf_fixture_api").empty()) return 2;
    }
    nfvendor::Library active({argv[1]});
    if(std::rename(argv[2],argv[1])) return 3;
    try { active.identity("nf_fixture_api"); } catch(const std::runtime_error&) { return 0; }
    return 4;
}
CPP
"${CXX:-c++}" -std=c++11 -fPIC -shared "$work/library.cpp" -o "$work/registered.so"
"${CXX:-c++}" -std=c++11 -I"$base/vendor" "$work/reload.cpp" -ldl -o "$work/reload"
cp "$work/registered.so" "$work/upgrade.so"
"$work/reload" "$work/registered.so" "$work/upgrade.so"
echo 'PASS one process repeatedly opens and releases a globally registered vendor runtime.'
