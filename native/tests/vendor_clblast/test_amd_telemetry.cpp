// Run the actual metadata parser using the documented OpenCL device-info ABI.
// No OpenCL context, AMD driver, GPU allocation or CLBlast library is needed.
#include "../../vendor/nf_clblast.cpp"
#include <cassert>

namespace nfvendor {
namespace {
std::array<std::size_t,2> testKiB{};
std::size_t kibFields=2;
std::array<U,4> testBdf{{3,0xb0,1,1}};
I NF_CL_CALL inspect(Card,U key,std::size_t capacity,void* out,std::size_t* size) {
    const UL total=64ULL<<20, limit=48ULL<<20;
    const U shared=0;
    const void* value=nullptr; std::size_t length=0;
    switch (key) {
    case 0x101f: value=&total; length=sizeof(total); break;
    case 0x1010: value=&limit; length=sizeof(limit); break;
    case 0x1035: value=&shared; length=sizeof(shared); break;
    case 0x4039: value=testKiB.data(); length=kibFields*sizeof(std::size_t); break;
    case 0x410f: value=testBdf.data(); length=sizeof(testBdf); break;
    default: return -30;
    }
    if (size) *size=length;
    if (out && capacity<length) return -30;
    if (out) std::memcpy(out,value,length);
    return 0;
}
void check_amd_metadata() {
    Api api; api.info=inspect;
    const std::string ext="cl_amd_device_attribute_query cl_khr_pci_bus_info";
    Device d; testKiB={{24576,8192}};
    memory(api,nullptr,ext,0x1002,d);
    assert(d.freeBytes==24*1048576 && d.maxAllocationBytes==8*1048576 && d.totalBytes==64*1048576);
    kibFields=1; d=Device(); memory(api,nullptr,ext,0x1002,d);
    assert(d.freeBytes==24*1048576 && d.maxAllocationBytes==48*1048576);
    testKiB[0]=65537; d=Device(); memory(api,nullptr,ext,0x1002,d);
    assert(std::isnan(d.freeBytes)); // Impossible free-memory readings cannot authorize execution.
    testKiB[0]=0; d=Device(); memory(api,nullptr,ext,0x1002,d);
    assert(d.freeBytes==0);
    kibFields=2; testKiB={{24576,40960}}; d=Device(); memory(api,nullptr,ext,0x1002,d);
    assert(d.maxAllocationBytes==48*1048576); // An inconsistent second field is not evidence.
    d=Device(); memory(api,nullptr,"",0x1002,d); assert(std::isnan(d.freeBytes));
    for (const std::string backend:{"clblast","clfft"}) {
        d=Device(); d.backend=backend;
        identity(api,nullptr,ext,0x1002,d);
        assert(d.id==backend+"-pci-0003:b0:01.1" && d.pciBusId=="0003:b0:01.1");
    }
    testBdf[3]=8; d=Device(); identity(api,nullptr,ext,0x1002,d); assert(d.id.empty());
}
} // namespace
} // namespace nfvendor
int main() { nfvendor::check_amd_metadata(); }
