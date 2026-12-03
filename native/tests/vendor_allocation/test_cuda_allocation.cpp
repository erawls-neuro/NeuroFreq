// Exercise strict identity parsing without a CUDA driver or physical GPU.
#include "../../vendor/nf_cuda_allocation.hpp"
#include <cassert>
int main() {
    using namespace nfvendor::allocation_detail;
    assert(dense_count("0,1,2")==3);
    for (const auto* s:{"","0,","0,0","01","1","1,0","0,2","0, 1","0,,1"})
        assert(dense_count(s)==0);
    const std::string id="GPU-01234567-89ab-cdef-ABCD-123456789012";
    assert(physical_uuid(id)=="0123456789abcdefabcd123456789012");
    assert(physical_uuid("GPU-00000000-0000-0000-0000-000000000000").empty());
    assert(physical_uuid("MIG-"+id).empty());
#ifdef __linux__
    std::string key; unsigned small=99;
    std::istringstream valid("Model: Tesla P4\nDevice Minor: 3\nGPU UUID: "+id+"\n");
    assert(read_card(valid,key,small) && small==3);
    std::istringstream missing("Device Minor: 3\n");
    assert(!read_card(missing,key,small));
    std::istringstream duplicate("GPU UUID: "+id+"\nGPU UUID: "+id+"\nDevice Minor: 3\n");
    assert(!read_card(duplicate,key,small));
    std::istringstream invalid("GPU UUID: "+id+"\nDevice Minor: -2\n");
    assert(!read_card(invalid,key,small));
#endif
}
