// Exercise the vendor's real workspace estimator and NF's pre-allocation gate.
// This translation unit is built only by test_pocl_mex.sh.
#define NF_CLBLAST_TEST_POCL_CPU 1
#include "../../vendor/nf_clblast.cpp"
#include <iostream>

namespace nfvendor {
bool check_workspace() {
    auto& api=runtime();
    const auto devices=enumerate(api);
    if (devices.size()!=1) throw std::runtime_error("Expected one PoCL CPU fixture");
    const auto& d=devices.front();
    Queue q=api.open(d.platform,d.card).queue.object;
    // The library chooses a direct or padded GEMM from its tuning database.
    // Inspect that exact decision rather than hard-coding a release threshold.
    for (std::size_t m:{513,1027,1537,2053}) {
        const std::size_t k=m-2,n=m+7;
        std::size_t bytes=0;
        checked(api.sbytes(columnMajor,noTranspose,noTranspose,m,n,k,0,m,0,k,0,m,&q,&bytes),"workspace query");
        if (!bytes) continue;
        const double operands=sizeof(float)*double(m*k+k*n+m*n);
        if (operands+bytes>d.descriptor.freeBytes) continue;
        // Supply valid host arrays so a regression admitting the job fails an
        // assertion on the returned outcome, even if the operation completes.
        std::vector<float> a(m*k),b(k*n),c(m*n);
        Gemm job(Precision::single,m,n,k,a.data(),b.data(),c.data(),operands);
        try { cl_gemm(d.descriptor.id,job); }
        catch (const std::runtime_error& e) {
            if (std::string(e.what()).find("operands and library workspace")==std::string::npos) throw;
            std::cout<<"PASS CLBlast rejected a budget covering only the operands; computed workspace "
                     <<bytes<<" bytes.\n";
            return true;
        }
        throw std::runtime_error("CLBlast ran an indirect GEMM over its allowance");
    }
    std::cout<<"No padded GEMM within the PoCL fixture budget for this tuning database.\n";
    return false;
}
}
int main() { nfvendor::check_workspace(); }
