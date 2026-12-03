#!/bin/sh
# From a Linux development host: sh native/tests/vendor_cuda_hip/run.sh
# Fake vendor libraries only enter the environment of this disposable test.
set -eu
test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
native=$(CDPATH= cd -- "$test_dir/../.." && pwd)
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT HUP INT TERM
cxx=${CXX:-c++}
"$cxx" -std=c++11 -Wall -Wextra -Werror -shared -fPIC "$test_dir/mock.cpp" -o "$stage/libnf_vendor_fixture.so"
for soname in libcuda.so.1 libcublas.so.13; do
    ln -s libnf_vendor_fixture.so "$stage/$soname"
done
# rocBLAS brings its own HIP dependency into scope. A newer standalone HIP
# must never be opened for allocations from that BLAS instance.
"$cxx" -x c++ -std=c++11 -fPIC -shared -L"$stage" -Wl,--no-as-needed \
    -lnf_vendor_fixture -o "$stage/librocblas.so.5" - <<'END_ROCBLAS'
extern "C" int nf_mock_rocblas_link_anchor(){return 0;}
END_ROCBLAS
"$cxx" -x c++ -std=c++11 -fPIC -shared -o "$stage/libamdhip64.so.7" - <<'END_HIP'
#include <cstdlib>
__attribute__((constructor)) static void wrong_runtime(){std::abort();}
END_HIP
"$cxx" -x c++ -std=c++11 -fPIC -shared -o "$stage/libnf_global_hip.so" - <<'END_GLOBAL'
#include <cstddef>
extern "C" int hipMalloc(void**,std::size_t){return 1;}
END_GLOBAL
# The gateway probes every provider. Suppress real OpenCL drivers in the
# isolated fixture process which intentionally clears inherited job masks.
"$cxx" -x c++ -std=c++11 -fPIC -shared -o "$stage/libOpenCL.so.1" - <<'END_OPENCL'
extern "C" int nf_mock_isolated_opencl(){return 0;}
END_OPENCL
"$cxx" -std=c++11 -Wall -Wextra -Werror -I"$native/vendor" "$test_dir/test.cpp" "$native/vendor/nf_cuda_hip.cpp" -ldl -o "$stage/check"
# No inherited CUDA/ROCm/Slurm masks or libraries may alter the fixtures.
env -i PATH="$PATH" LD_LIBRARY_PATH="$stage" "$stage/check"
# Supply OCTAVE to also build and invoke the shipped gateway through the
# interpreter's own MEX ABI. Both precisions and the reported budget travel
# through mxArray arguments exactly as they do in a dispatched user call.
if [ -n "${OCTAVE:-}" ]; then
    env -i PATH="$PATH" LD_LIBRARY_PATH="$stage${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
        NF_VENDOR_TEST_SRC="$native/vendor" NF_VENDOR_TEST_STAGE="$stage" \
        "$OCTAVE" -qf --eval "
            src=getenv('NF_VENDOR_TEST_SRC'); stage=getenv('NF_VENDOR_TEST_STAGE');
            cd(stage);
            sources=dir(fullfile(src,'nf_*.cpp'));
            portable=cellfun(@(n) fullfile(src,n),{sources.name},'UniformOutput',false);
            mkoctfile('--mex','-o','hnf_vendor_gpu_mex.mex', ...
                fullfile(src,'hnf_vendor_gpu_mex.cpp'), portable{:}, '-ldl');
            devices=hnf_vendor_gpu_mex('probe');
            for backend={'cublas','rocblas'}
                g=devices(strcmp({devices.backend},backend{1})); assert(numel(g)==2);
                for precision={'single','double'}
                    A=reshape(cast(1:6,precision{1}),[2,3]);
                    B=reshape(cast(1:12,precision{1}),[3,4]);
                    C=hnf_vendor_gpu_mex('gemm',g(2).id,A,B,2^27);
                    assert(isequal(C,A*B));
                    for imagA=0:1
                        for imagB=0:1
                            if ~imagA && ~imagB, continue; end
                            L=A; R=B;
                            if imagA, L=complex(A,flipud(A)-2); end
                            if imagB, R=complex(B,fliplr(B)+1); end
                            C=hnf_vendor_gpu_mex('cgemm',g(2).id,L,R,2^27);
                            assert(isequal(C,L*R) && strcmp(class(C),precision{1}));
                        end
                    end
                    rejected=false; try
                        C=hnf_vendor_gpu_mex('gemm',g(2).id,A,B,300);
                    catch e
                        rejected=strcmp(e.identifier,'NeuroFreq:VendorGPU');
                    end
                    assert(rejected);
                end
            end
            disp(['PASS production vendor MEX through Octave ' version]);
        "
    # Now exercise native library lifetimes with the host's real provider
    # stack and original scheduler constraints. A second dlopen of some
    # versions of HIP once aborted the whole interpreter on CPU-only hosts.
    NF_VENDOR_TEST_STAGE="$stage" "$OCTAVE" -qf --eval "
        cd(getenv('NF_VENDOR_TEST_STAGE'));
        for pass=1:12
            clear hnf_vendor_gpu_mex;
            [devices,notes]=hnf_vendor_gpu_mex('probe');
            assert(isstruct(devices) && iscell(notes));
        end
        disp(['PASS twelve host-library probes across MEX clear, Octave ' version]);
    "
fi
