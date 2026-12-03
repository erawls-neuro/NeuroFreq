#!/bin/sh
# Linux conformance fixture. Link one AMD hipFFT wrapper against its own
# dependency graph, just like the real stack. No physical GPU is required.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
native=$(CDPATH= cd -- "$here/../.." && pwd)
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT HUP INT TERM
cxx=${CXX:-c++}
"$cxx" -std=c++11 -Wall -Wextra -Werror -fPIC -shared "$here/../vendor_cuda_hip/mock.cpp" -o "$stage/libnf_driver_fixture.so"
ln -s libnf_driver_fixture.so "$stage/libcuda.so.1"
"$cxx" -std=c++11 -Wall -Wextra -Werror -fPIC -shared "$here/mock_fft.cpp" -o "$stage/libnf_fft_fixture.so"
ln -s libnf_fft_fixture.so "$stage/libcufft.so.12"
"$cxx" -x c++ -shared -fPIC -L"$stage" -Wl,--no-as-needed -lnf_driver_fixture -lnf_fft_fixture -o "$stage/libhipfft.so.1" - <<'WRAPPER'
extern "C" int fixture_anchor() {return 0;}
WRAPPER
"$cxx" -x c++ -shared -fPIC -o "$stage/libcublas.so.13" - <<'BLAS'
#include <cstdlib>
__attribute__((constructor)) static void entered(){setenv("NF_TEST_TOUCHED_BLAS","1",1);}
BLAS
ln -s libcublas.so.13 "$stage/librocblas.so.5"
"$cxx" -std=c++11 -Wall -Wextra -Werror "$here/test.cpp" "$native/vendor/nf_vendor_fft.cpp" -ldl -o "$stage/test"
env -i PATH="$PATH" LD_LIBRARY_PATH="$stage" "$stage/test"
if [ -n "${OCTAVE:-}" ]; then
    # Hide unrelated system OpenCL providers from the synthetic batch.
    ln -s libcublas.so.13 "$stage/libOpenCL.so.1"
    env -i PATH="$PATH" LD_LIBRARY_PATH="$stage${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" \
        NF_FFT_STAGE="$stage" NF_FFT_SRC="$native/vendor" "$OCTAVE" -qf --eval "
          cd(getenv('NF_FFT_STAGE')); src=getenv('NF_FFT_SRC');
          files=dir(fullfile(src,'nf_*.cpp')); units=cellfun(@(x) fullfile(src,x),{files.name},'UniformOutput',false);
          mkoctfile('--mex','-o','hnf_vendor_gpu_mex.mex',fullfile(src,'hnf_vendor_gpu_mex.cpp'),units{:},'-ldl');
          rows=hnf_vendor_gpu_mex('probe');
          for backend={'cufft','rocfft'}
            g=rows(strcmp({rows.backend},backend{1})); assert(numel(g)==2 && all(ismember({'fft','ifft'},g(2).executionOps)));
            for cls={'single','double'}
              ar=reshape(cast(sin(1:35),cls{1}),7,5); ai=reshape(cast(cos(1:35),cls{1}),7,5);
              for x={ar, complex(ar,ai)}
                for op={'fft','ifft'}
                  observed=hnf_vendor_gpu_mex(op{1},g(2).id,x{1},2^20);
                  expected=feval(op{1},x{1},[],1);
                  assert(strcmp(class(observed),cls{1}) && isequal(size(observed),size(expected)));
                  assert(max(abs(observed(:)-expected(:)))<32*eps(cls{1})*7);
                end
              end
            end
          end
          disp(['PASS independent cuFFT and rocFFT through compiled Octave ' version ' MEX.']);
        "
fi
