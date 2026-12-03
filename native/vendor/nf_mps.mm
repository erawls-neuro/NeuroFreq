// Apple Metal Performance Shaders implementation of real single-precision GEMM.
// The SDK supplies method signatures. The system frameworks and Objective-C
// classes are resolved at run time, so an unusable MPS installation yields no
// routable provider and never becomes a MEX loader dependency.
#include "nf_vendor.hpp"
#include <stdexcept>
#include <Availability.h>
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 101300 && __has_include(<MetalPerformanceShaders/MetalPerformanceShaders.h>)
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <MetalPerformanceShaders/MetalPerformanceShaders.h>
#include "nf_mps_layout.hpp"
#include "nf_visibility.hpp"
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
    Class descriptor = Nil, matrix = Nil, multiply = Nil;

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
    }
    ~Frameworks() {
        if (mps) dlclose(mps);
        if (metal) dlclose(metal);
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

MPSMatrix* create_matrix(id<MTLDevice> device, MpsView shape, const void* source) {
    // Packed FP32 rows are valid MPS descriptors. They avoid padding buffers
    // and make MATLAB's live allocation accounting match the actual request.
    const auto bytes = shape.bytes();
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
    MPSMatrixDescriptor* desc = [api().descriptor matrixDescriptorWithRows:shape.rows columns:shape.columns
                                    rowBytes:shape.columns * sizeof(float) dataType:MPSDataTypeFloat32];
    if (!desc) throw std::runtime_error("MPS rejected the matrix descriptor");
    MPSMatrix* view = [[api().matrix alloc] initWithBuffer:buffer descriptor:desc];
    if (!view) throw std::runtime_error("MPS rejected the matrix buffer");
    return view;
}

void run(id<MTLDevice> gpu, const Gemm& job) {
    const MpsLayout plan(job);
    const auto l = plan.left.bytes(), r = plan.right.bytes(), c = plan.result.bytes();
    const auto limit = std::numeric_limits<std::size_t>::max();
    if (r > limit - l || c > limit - (l + r)) throw std::runtime_error("MPS job byte count overflow");
    Device d = describe(gpu);
    if (!(std::max({l,r,c}) <= d.maxAllocationBytes && l + r + c <= d.recommendedAvailableBytes &&
          l + r + c <= job.budgetBytes))
        throw std::runtime_error("MPS buffer limit or live recommended allowance is insufficient");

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
    // Managed storage on a discrete card needs a GPU -> CPU synchronization
    // in the same command stream. A unified shared buffer needs only the wait.
    if (result.data.storageMode == MTLStorageModeManaged) {
        id<MTLBlitCommandEncoder> blit = [command blitCommandEncoder];
        if (!blit) throw std::runtime_error("Cannot synchronize the MPS result");
        [blit synchronizeResource:result.data];
        [blit endEncoding];
    }
    [command commit];
    [command waitUntilCompleted];
    if (command.status != MTLCommandBufferStatusCompleted)
        throw std::runtime_error("MPS execution failed: " + utf8(command.error.localizedDescription));
    std::memcpy(job.c, result.data.contents, c);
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

void mps_gemm(const std::string& target, const Gemm& job) {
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
            throw std::runtime_error("MPS SGEMM failed: " + utf8(exception.reason));
        }
    }
}
}
#else
// Older build SDKs can still provide a gateway for other vendors. This
// build of the optional MPS provider has no matrix API to expose.
namespace nfvendor {
std::vector<Device> mps_devices() { return {}; }
void mps_gemm(const std::string&, const Gemm&) {
    throw std::runtime_error("The build SDK did not provide the MPS matrix API");
}
}
#endif
