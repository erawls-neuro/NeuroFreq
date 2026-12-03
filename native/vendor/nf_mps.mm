// Apple Metal Performance Shaders matrix multiplication, factorization and solve in FP32.
// The SDK supplies method signatures. The system frameworks and Objective-C
// classes are resolved at run time, so an unusable MPS installation yields no
// routable provider and never becomes a MEX loader dependency.
#include "nf_opencl_metal.hpp"
#include <stdexcept>
#include <Availability.h>
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 101300 && __has_include(<MetalPerformanceShaders/MetalPerformanceShaders.h>)
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <MetalPerformanceShaders/MetalPerformanceShaders.h>
#include "nf_mps_layout.hpp"
#include "nf_visibility.hpp"
#include "nf_solver_checks.hpp"
#include <algorithm>
#include <cstring>
#include <dlfcn.h>
#include <sstream>

namespace nfvendor {
namespace {
std::string utf8(NSString* value) {
    const char* text = [value UTF8String];
    return text ? text : "";
}

struct Frameworks {
    typedef NSArray<id<MTLDevice>>* (*CopyDevices)() __attribute__((ns_returns_retained));
    typedef BOOL (*SupportsDevice)(id<MTLDevice>);
    void* metal = nullptr;
    void* mps = nullptr;
    CopyDevices devices = nullptr;
    SupportsDevice supported = nullptr;
    Class descriptor = Nil, matrix = Nil, multiply = Nil, cholesky = Nil, triangular = Nil;

    Frameworks() {
        metal = dlopen("/System/Library/Frameworks/Metal.framework/Metal", RTLD_LOCAL | RTLD_NOW);
        if (!metal) return;
        mps = dlopen("/System/Library/Frameworks/MetalPerformanceShaders.framework/MetalPerformanceShaders",
                     RTLD_LOCAL | RTLD_NOW);
        if (!mps) return;
        devices = reinterpret_cast<CopyDevices>(dlsym(metal, "MTLCopyAllDevices"));
        supported = reinterpret_cast<SupportsDevice>(dlsym(mps, "MPSSupportsMTLDevice"));
        descriptor = NSClassFromString(@"MPSMatrixDescriptor");
        matrix = NSClassFromString(@"MPSMatrix");
        multiply = NSClassFromString(@"MPSMatrixMultiplication");
        cholesky = NSClassFromString(@"MPSMatrixDecompositionCholesky");
        triangular = NSClassFromString(@"MPSMatrixSolveTriangular");
    }
    ~Frameworks() {
        if (mps) dlclose(mps);
        if (metal) dlclose(metal);
    }
    bool hasCholesky() const {
        return [cholesky instancesRespondToSelector:@selector(initWithDevice:lower:order:)] &&
            [cholesky instancesRespondToSelector:@selector(encodeToCommandBuffer:sourceMatrix:resultMatrix:status:)];
    }
    bool hasTriangular() const {
        return [triangular instancesRespondToSelector:@selector(initWithDevice:right:upper:transpose:unit:order:numberOfRightHandSides:alpha:)] &&
            [triangular instancesRespondToSelector:@selector(encodeToCommandBuffer:sourceMatrix:rightHandSideMatrix:solutionMatrix:)];
    }
    bool available() const {
        return devices && supported &&
            [descriptor respondsToSelector:@selector(matrixDescriptorWithRows:columns:rowBytes:dataType:)] &&
            [matrix instancesRespondToSelector:@selector(initWithBuffer:descriptor:)] &&
            [multiply instancesRespondToSelector:@selector(initWithDevice:transposeLeft:transposeRight:resultRows:resultColumns:interiorColumns:alpha:beta:)] &&
            [multiply instancesRespondToSelector:@selector(encodeToCommandBuffer:leftMatrix:rightMatrix:resultMatrix:)];
    }
};

const Frameworks& api() {
    static const Frameworks framework;
    return framework;
}

std::string identifier(id<MTLDevice> gpu) {
    if (![gpu respondsToSelector:@selector(registryID)] || !gpu.registryID) return {};
    std::ostringstream out;
    out << "mps-registry-" << std::hex << gpu.registryID;
    return out.str();
}

Device describe(id<MTLDevice> gpu) {
    Device d;
    d.id = identifier(gpu);
    d.chol = api().hasCholesky();
    d.trsm = api().hasTriangular();
    d.idSource = "registry-id";
    d.backend = "mps";
    d.platform = "Metal";
    d.name = utf8(gpu.name);
    if (d.name.find("AMD") != std::string::npos || d.name.find("Radeon") != std::string::npos ||
        d.name.find("FirePro") != std::string::npos) d.vendor = "AMD";
    else if (d.name.find("Apple") != std::string::npos) d.vendor = "Apple";
    else if (d.name.find("Intel") != std::string::npos) d.vendor = "Intel";
    else if (d.name.find("NVIDIA") != std::string::npos) d.vendor = "NVIDIA";
    d.driver = utf8([NSProcessInfo processInfo].operatingSystemVersionString);
    NSBundle* bundle = [NSBundle bundleForClass:api().multiply];
    NSString* version = [bundle objectForInfoDictionaryKey:@"CFBundleVersion"];
    d.library = "MPSMatrix/" + utf8(version) + " " + d.driver;
    // The process working-set recommendation is distinct from free VRAM.
    // An exhausted allowance is known zero; absent properties stay NaN.
    if ([gpu respondsToSelector:@selector(recommendedMaxWorkingSetSize)] &&
        [gpu respondsToSelector:@selector(currentAllocatedSize)]) {
        const uint64_t limit = gpu.recommendedMaxWorkingSetSize, used = gpu.currentAllocatedSize;
        d.recommendedAvailableBytes = limit > used ? limit - used : 0;
    }
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 101400
    if (@available(macOS 10.14, *)) d.maxAllocationBytes = gpu.maxBufferLength;
#endif
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 101500
    if (@available(macOS 10.15, *)) d.memoryDomain = gpu.hasUnifiedMemory ? "shared" : "device";
#endif
    return d;
}

id<MTLBuffer> host_buffer(id<MTLDevice> device, std::size_t bytes, const void* source) {
    // Shared storage suits a unified GPU. Managed storage on an Intel Mac
    // lets a discrete GPU work on its device-side copy. Both require host
    // backing, which placement must charge to the host budget.
    MTLResourceOptions storage = MTLResourceStorageModeManaged;
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 101500
    if (@available(macOS 10.15, *)) {
        if (device.hasUnifiedMemory) storage = MTLResourceStorageModeShared;
    }
#endif
    id<MTLBuffer> buffer = [device newBufferWithLength:bytes options:storage];
    if (!buffer || !buffer.contents) throw std::runtime_error("Could not allocate a CPU-visible Metal buffer");
    if (source) {
        std::memcpy(buffer.contents, source, bytes);
        if (buffer.storageMode == MTLStorageModeManaged) [buffer didModifyRange:NSMakeRange(0,bytes)];
    }
    return buffer;
}

MPSMatrix* create_matrix(id<MTLDevice> device, MpsView shape, const void* source) {
    // Packed FP32 rows avoid extra staging and transpose copies.
    id<MTLBuffer> buffer=host_buffer(device,shape.bytes(),source);
    MPSMatrixDescriptor* desc = [api().descriptor matrixDescriptorWithRows:shape.rows columns:shape.columns
                                    rowBytes:shape.columns * sizeof(float) dataType:MPSDataTypeFloat32];
    if (!desc) throw std::runtime_error("MPS rejected the matrix descriptor");
    MPSMatrix* view = [[api().matrix alloc] initWithBuffer:buffer descriptor:desc];
    if (!view) throw std::runtime_error("MPS rejected the matrix buffer");
    return view;
}

// MPS may also allocate device resources when creating or encoding a kernel.
// Charge declared buffers first, then check the process allocation delta after
// encoding, before submission. Drivers can still reject work at commit time.
struct Budget {
    double ceiling;
    uint64_t initial;
    Budget(id<MTLDevice> gpu,double jobBudget,std::initializer_list<std::size_t> sizes) {
        const Device d=describe(gpu);
        ceiling=std::min(d.recommendedAvailableBytes,jobBudget);
        initial=[gpu respondsToSelector:@selector(currentAllocatedSize)]?gpu.currentAllocatedSize:0;
        long double bytes=0;
        for(auto n:sizes) {
            if(!(n<=d.maxAllocationBytes)) throw std::runtime_error("MPS buffer exceeds device limit");
            bytes+=n;
        }
        if(!(bytes<=ceiling) || !(bytes<=jobBudget)) throw std::runtime_error("MPS buffers exceed live allowance");
    }
    void checkEncoded(id<MTLDevice> gpu) const {
        const uint64_t now=gpu.currentAllocatedSize;
        if((now>initial && now-initial>ceiling) || now>gpu.recommendedMaxWorkingSetSize)
            throw std::runtime_error("Encoded MPS kernel exceeds live device allowance");
    }
};

// Synchronization is encoded after computation and before committing the
// command buffer, including for the Cholesky status word on discrete Macs.
void complete(id<MTLDevice> gpu,id<MTLCommandBuffer> command,const Budget& budget,
              id<MTLBuffer> result,id<MTLBuffer> status=nil) {
    if(result.storageMode==MTLStorageModeManaged || (status && status.storageMode==MTLStorageModeManaged)) {
        id<MTLBlitCommandEncoder> blit=[command blitCommandEncoder];
        if(!blit) throw std::runtime_error("Cannot synchronize MPS result");
        if(result.storageMode==MTLStorageModeManaged) [blit synchronizeResource:result];
        if(status && status.storageMode==MTLStorageModeManaged) [blit synchronizeResource:status];
        [blit endEncoding];
    }
    budget.checkEncoded(gpu);
    [command commit]; [command waitUntilCompleted];
    if(command.status!=MTLCommandBufferStatusCompleted)
        throw std::runtime_error("MPS execution failed: "+utf8(command.error.localizedDescription));
}

void run(id<MTLDevice> gpu, const Gemm& job) {
    const MpsLayout plan(job);
    const auto c=plan.result.bytes();
    Budget budget(gpu,job.budgetBytes,{plan.left.bytes(),plan.right.bytes(),c});
    id<MTLCommandQueue> queue = [gpu newCommandQueue];
    id<MTLCommandBuffer> command = [queue commandBuffer];
    if (!command) throw std::runtime_error("Cannot create a Metal command buffer");
    MPSMatrix* left = create_matrix(gpu, plan.left, plan.leftData);
    MPSMatrix* right = create_matrix(gpu, plan.right, plan.rightData);
    MPSMatrix* result = create_matrix(gpu, plan.result, nullptr);
    MPSMatrixMultiplication* multiply = [[api().multiply alloc] initWithDevice:gpu
        transposeLeft:NO transposeRight:NO resultRows:plan.result.rows resultColumns:plan.result.columns
        interiorColumns:plan.left.columns alpha:1.0 beta:0.0];
    if (!multiply) throw std::runtime_error("Cannot initialize MPS SGEMM");
    [multiply encodeToCommandBuffer:command leftMatrix:left rightMatrix:right resultMatrix:result];
    complete(gpu,command,budget,result.data);
    std::memcpy(job.c, result.data.contents, c);
}

void run(id<MTLDevice> gpu,const Chol& job) {
    if(job.precision!=Precision::single || !job.a || !job.c || !api().hasCholesky())
        throw std::runtime_error("MPS Cholesky unavailable for this signature");
    const MpsView square{job.n,job.n};
    Budget budget(gpu,job.budgetBytes,{square.bytes(),sizeof(MPSMatrixDecompositionStatus)});
    id<MTLCommandQueue> queue=[gpu newCommandQueue];
    id<MTLCommandBuffer> command=[queue commandBuffer];
    if(!command) throw std::runtime_error("Cannot create MPS command buffer");
    const auto initial=MPSMatrixDecompositionStatusFailure;
    id<MTLBuffer> status=host_buffer(gpu,sizeof(initial),&initial);
    MPSMatrix* matrix=create_matrix(gpu,square,job.a);
    // MPS sees A-transpose. The requested lower triangle is upper in the
    // row-major view. MPS explicitly permits complete in-place Cholesky.
    MPSMatrixDecompositionCholesky* kernel=[[api().cholesky alloc]
        initWithDevice:gpu lower:!job.lower order:job.n];
    if(!kernel) throw std::runtime_error("Cannot initialize MPS Cholesky");
    [kernel encodeToCommandBuffer:command sourceMatrix:matrix resultMatrix:matrix status:status];
    complete(gpu,command,budget,matrix.data,status);
    MPSMatrixDecompositionStatus result=MPSMatrixDecompositionStatusFailure;
    std::memcpy(&result,status.contents,sizeof(result));
    if(result!=MPSMatrixDecompositionStatusSuccess)
        throw std::runtime_error("MPS Cholesky requires the host pivot/status convention");
    std::memcpy(job.c,matrix.data.contents,square.bytes());
    finish_chol<float>(job);
}

void run(id<MTLDevice> gpu,const Trsm& job) {
    if(job.precision!=Precision::single || !job.a || !job.b || !job.c || !api().hasTriangular())
        throw std::runtime_error("MPS triangular solve unavailable for this signature");
    const MpsView a{job.n,job.n}, rhs{job.nrhs,job.n};
    // The Apple API does not specify an in-place solve. Reserve distinct
    // right-hand-side and output buffers and retain both through completion.
    Budget budget(gpu,job.budgetBytes,{a.bytes(),rhs.bytes(),rhs.bytes()});
    check_trsm_diagonal<float>(job);
    id<MTLCommandQueue> queue=[gpu newCommandQueue];
    id<MTLCommandBuffer> command=[queue commandBuffer];
    if(!command) throw std::runtime_error("Cannot create MPS command buffer");
    MPSMatrix* coeff=create_matrix(gpu,a,job.a);
    MPSMatrix* b=create_matrix(gpu,rhs,job.b);
    MPSMatrix* x=create_matrix(gpu,rhs,nullptr);
    // A X = B becomes X-transpose A-transpose = B-transpose. Each row
    // in the row-major RHS view is one independent right-hand side.
    MPSMatrixSolveTriangular* kernel=[[api().triangular alloc] initWithDevice:gpu
        right:YES upper:job.lower transpose:NO unit:NO order:job.n numberOfRightHandSides:job.nrhs alpha:1.0];
    if(!kernel) throw std::runtime_error("Cannot initialize MPS triangular solve");
    [kernel encodeToCommandBuffer:command sourceMatrix:coeff rightHandSideMatrix:b solutionMatrix:x];
    complete(gpu,command,budget,x.data);
    std::memcpy(job.c,x.data.contents,rhs.bytes());
}

}

bool metal_opencl_capacity(std::uint64_t registry,Device& device) {
    @autoreleasepool {
        @try {
            if (!registry || !api().devices) return false;
            id<MTLDevice> match=nil;
            for (id<MTLDevice> gpu in api().devices()) {
                if (![gpu respondsToSelector:@selector(registryID)] || gpu.registryID!=registry) continue;
                if (match) return false;
                match=gpu;
            }
            if (!match) return false;
            if ([match respondsToSelector:@selector(recommendedMaxWorkingSetSize)] &&
                [match respondsToSelector:@selector(currentAllocatedSize)]) {
                uint64_t limit=match.recommendedMaxWorkingSetSize, used=match.currentAllocatedSize;
                device.recommendedAvailableBytes=limit>used?limit-used:0;
            }
            return true;
        } @catch (NSException* exception) {
            (void)exception; return false;
        }
    }
}

std::vector<Device> mps_devices() {
    @autoreleasepool {
        @try {
            std::vector<Device> result;
            if (!provider_allowed("mps") || !api().available()) return result;
            for (id<MTLDevice> gpu in api().devices()) {
                if (!identifier(gpu).empty() && api().supported(gpu)) result.push_back(describe(gpu));
            }
            return result;
        } @catch (NSException* exception) {
            throw std::runtime_error("MPS inventory failed: " + utf8(exception.reason));
        }
    }
}

template<class Job> void run_selected(const std::string& target, const Job& job) {
    @autoreleasepool {
        @try {
            if (!provider_allowed("mps") || !api().available())
                throw std::runtime_error("MPS is unavailable in this allocation");
            id<MTLDevice> selected = nil;
            for (id<MTLDevice> gpu in api().devices()) {
                if (!target.empty() && identifier(gpu) == target && api().supported(gpu)) {
                    if (selected) throw std::runtime_error("Ambiguous Metal registry ID");
                    selected = gpu;
                }
            }
            if (!selected) throw std::runtime_error("Selected MPS device is no longer available");
            run(selected, job);
        } @catch (NSException* exception) {
            throw std::runtime_error("MPS matrix operation failed: " + utf8(exception.reason));
        }
    }
}
void mps_gemm(const std::string& id,const Gemm& job){run_selected(id,job);}
void mps_chol(const std::string& id,const Chol& job){run_selected(id,job);}
void mps_trsm(const std::string& id,const Trsm& job){run_selected(id,job);}

}
#else
// Older build SDKs can still provide a gateway for other vendors. This
// build of the optional MPS provider has no matrix API to expose.
namespace nfvendor {
bool metal_opencl_capacity(std::uint64_t,Device&) { return false; }
std::vector<Device> mps_devices() { return {}; }
void mps_gemm(const std::string&, const Gemm&) {
    throw std::runtime_error("The build SDK did not provide the MPS matrix API");
}
void mps_chol(const std::string&,const Chol&) {throw std::runtime_error("MPS Cholesky is unavailable in this SDK");}
void mps_trsm(const std::string&,const Trsm&) {throw std::runtime_error("MPS triangular solve is unavailable in this SDK");}

}
#endif
