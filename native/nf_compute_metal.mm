// Independent macOS compute provider. It uses OS Metal devices, Foundation
// and a runtime-compiled MSL kernel; OpenCL and MATLAB GPU support are optional.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "nf_compute_protocol.hpp"
#include <cstring>
#include <iomanip>
#include <sstream>

namespace nf {
std::string quote(const std::string&); // same JSON encoding as the OpenCL adapter

static std::string stringValue(NSString* s) {
    const char* utf=s.UTF8String;
    return utf?utf:"";
}
static std::string registryId(id<MTLDevice> dev) {
    if (@available(macOS 10.13, *)) {
        if(dev.registryID) {
            std::ostringstream id;
            id<<"metal-registry-"<<std::hex<<dev.registryID;
            return id.str();
        }
    }
    return {};
}
static NSUInteger maxBuffer(id<MTLDevice> dev) {
    if (@available(macOS 10.14, *)) return dev.maxBufferLength;
    return 0;
}
static uint64_t recommendedAvailable(id<MTLDevice> dev) {
    if (@available(macOS 10.13, *)) {
        uint64_t ceiling=dev.recommendedMaxWorkingSetSize;
        uint64_t consumed=dev.currentAllocatedSize;
        return ceiling>consumed?ceiling-consumed:0;
    }
    return 0;
}
std::vector<std::string> metalInventory(const std::string& target) {
    @autoreleasepool {
        std::vector<std::string> rows;
        for(id<MTLDevice> dev in MTLCopyAllDevices()) {
            auto identifier=registryId(dev);
            if(identifier.empty() || (!target.empty() && identifier!=target)) continue;
            std::string domain="null";
            if (@available(macOS 10.15, *)) domain=quote(dev.hasUnifiedMemory?"shared":"device");
            const auto limit=maxBuffer(dev);
            const auto available=recommendedAvailable(dev);
            std::string name=stringValue(dev.name),vendor;
            if(name.find("AMD")!=std::string::npos || name.find("Radeon")!=std::string::npos || name.find("FirePro")!=std::string::npos) vendor="AMD";
            else if(name.find("Apple")!=std::string::npos) vendor="Apple";
            else if(name.find("Intel")!=std::string::npos) vendor="Intel";
            else if(name.find("NVIDIA")!=std::string::npos || name.find("GeForce")!=std::string::npos) vendor="NVIDIA";
            // Keep the record field set identical across backends for MATLAB's
            // JSON struct-array decoder. Working-set budget is not free VRAM.
            std::ostringstream o;
            o<<"{\"id\":"<<quote(identifier)<<",\"idSource\":\"registry-id\",\"name\":"<<quote(name)
             <<",\"vendor\":"<<(vendor.empty()?"null":quote(vendor))<<",\"architecture\":null"
             <<",\"backend\":\"metal\",\"executionOps\":[\"permute\",\"gemm\"],\"platform\":\"Metal\""
             <<",\"driver\":"<<quote(stringValue([[NSProcessInfo processInfo] operatingSystemVersionString]))
             <<",\"uuid\":null,\"pciBusId\":null,\"rocrUuid\":null,\"totalBytes\":null,\"freeBytes\":null"
             <<",\"recommendedAvailableBytes\":"<<(available?std::to_string(available):"null")
             <<",\"memoryDomain\":"<<domain<<",\"maxAllocationBytes\":"<<(limit?std::to_string(limit):"null")
             <<",\"computeUnits\":null,\"coresFP32\":null,\"coresFP64\":null,\"coresTensor\":null,\"fp64\":false}";
            rows.push_back(o.str());
        }
        return rows;
    }
}
static id<MTLBuffer> inputBuffer(id<MTLDevice> dev,const std::string& path,uint32_t length) {
    auto input=readArray(path,length);
    // Let Metal select managed/discrete or shared/unified storage. A managed
    // upload requires a CPU modification notification before the GPU sees it.
    id<MTLBuffer> buf=[dev newBufferWithLength:length options:MTLResourceCPUCacheModeDefaultCache];
    if(!buf || !buf.contents) throw std::runtime_error("Cannot allocate Metal input buffer");
    std::memcpy(buf.contents,input.data(),length);
    if(buf.storageMode==MTLStorageModeManaged) [buf didModifyRange:NSMakeRange(0,length)];
    return buf;
}
static NSString* kernelText(const Job& j) {
    if(j.operation=="gemm") {
        // One scalar per column-major output. CPU GEMM can use a different
        // reduction order or FMA, so this is exposed only for relaxed jobs.
        return @"#include <metal_stdlib>\nusing namespace metal;\n"
            "kernel void nf_run(device const float* a [[buffer(0)]],device const float* b [[buffer(1)]],"
            "device float* out [[buffer(2)]],constant uint* q [[buffer(3)]],uint2 i [[thread_position_in_grid]],"
            "uint2 t [[thread_position_in_threadgroup]]) {"
            "uint m=q[0],n=q[1],k=q[2]; threadgroup float ta[8][8],tb[8][8]; float sum=0;"
            "for(uint p=0;p<k;p+=8){ta[t.y][t.x]=i.x<m && p+t.y<k?a[i.x+(p+t.y)*m]:0.0f;"
            "tb[t.y][t.x]=i.y<n && p+t.x<k?b[p+t.x+i.y*k]:0.0f;"
            "threadgroup_barrier(mem_flags::mem_threadgroup);"
            "for(uint j=0;j<min(8u,k-p);++j)sum+=ta[j][t.x]*tb[t.y][j];"
            "threadgroup_barrier(mem_flags::mem_threadgroup);}"
            "if(i.x<m && i.y<n) out[i.x+i.y*m]=sum; }";
    }
    NSString* type=j.width==1?@"uchar":j.width==2?@"ushort":j.width==4?@"uint":j.width==8?@"uint2":@"uint4";
    return [NSString stringWithFormat:@"#include <metal_stdlib>\nusing namespace metal;\ntypedef %@ record;\n"
            "kernel void nf_run(device const record* in [[buffer(0)]],device record* out [[buffer(1)]],"
            "constant uint* s [[buffer(2)]],uint i [[thread_position_in_grid]]) {"
            "if(i>=s[33]) return; uint left=i,src=0; for(uint d=s[32];d>0;--d){ uint v=left/s[d-1];"
            "left-=v*s[d-1]; src+=v*s[16+d-1];} out[i]=in[src];}",type];
}
void executeMetal(const std::string& target,const Job& j) {
    @autoreleasepool {
        id<MTLDevice> dev=nil;
        for(id<MTLDevice> candidate in MTLCopyAllDevices())
            if(registryId(candidate)==target) {
                if(dev) throw std::runtime_error("Ambiguous Metal registry identifier");
                dev=candidate;
            }
        if(!dev) throw std::runtime_error("Metal device is no longer visible");
        if(j.operation=="gemm" && j.precision!="single") throw std::runtime_error("Metal GEMM implements FP32 only");
        const auto limit=maxBuffer(dev);
        const auto budget=recommendedAvailable(dev);
        if(!limit || std::max({j.bytesA,j.bytesB,j.bytesOut})>limit ||
           !budget || uint64_t(j.bytesA)+j.bytesB+j.bytesOut+256>budget)
            throw std::runtime_error("Job exceeds the current Metal working-set or buffer budget");
        id<MTLCommandQueue> queue=[dev newCommandQueue];
        id<MTLCommandBuffer> cmd=[queue commandBuffer];
        id<MTLBuffer> a=inputBuffer(dev,j.inputA,j.bytesA);
        id<MTLBuffer> b=j.operation=="gemm"?inputBuffer(dev,j.inputB,j.bytesB):nil;
        id<MTLBuffer> out=[dev newBufferWithLength:j.bytesOut options:MTLResourceCPUCacheModeDefaultCache];
        if(!cmd || !out || !out.contents) throw std::runtime_error("Cannot create Metal command buffer or output");
        if(j.operation=="permute" && j.identity) {
            id<MTLBlitCommandEncoder> copy=[cmd blitCommandEncoder];
            if(!copy) throw std::runtime_error("Cannot create Metal copy encoder");
            [copy copyFromBuffer:a sourceOffset:0 toBuffer:out destinationOffset:0 size:j.bytesOut];
            [copy endEncoding];
        } else {
            NSError* error=nil;
            MTLCompileOptions* options=[MTLCompileOptions new];
            options.fastMathEnabled=NO;
            id<MTLLibrary> lib=[dev newLibraryWithSource:kernelText(j) options:options error:&error];
            if(!lib) throw std::runtime_error("Metal compilation failed: "+stringValue(error.localizedDescription));
            id<MTLFunction> fun=[lib newFunctionWithName:@"nf_run"];
            if(!fun) throw std::runtime_error("Missing Metal entry point");
            id<MTLComputePipelineState> pipe=[dev newComputePipelineStateWithFunction:fun error:&error];
            if(!pipe) throw std::runtime_error("Metal pipeline failed: "+stringValue(error.localizedDescription));
            id<MTLComputeCommandEncoder> enc=[cmd computeCommandEncoder];
            if(!enc) throw std::runtime_error("Cannot create Metal compute encoder");
            [enc setComputePipelineState:pipe];
            [enc setBuffer:a offset:0 atIndex:0];
            if(j.operation=="permute") {
                std::array<uint32_t,34> desc{};
                std::copy(j.outputStride.begin(),j.outputStride.end(),desc.begin());
                std::copy(j.mappedInputStride.begin(),j.mappedInputStride.end(),desc.begin()+16);
                desc[32]=j.axes; desc[33]=j.count;
                [enc setBuffer:out offset:0 atIndex:1];
                [enc setBytes:desc.data() length:sizeof(desc) atIndex:2];
            } else {
                const uint32_t dims[]={j.m,j.n,j.k};
                [enc setBuffer:b offset:0 atIndex:1];
                [enc setBuffer:out offset:0 atIndex:2];
                [enc setBytes:dims length:sizeof(dims) atIndex:3];
            }
            // dispatchThreadgroups works on older macOS Metal feature sets.
            // Every kernel guards the final partial workgroup.
            if(j.operation=="gemm") {
                if(pipe.maxTotalThreadsPerThreadgroup<64)
                    throw std::runtime_error("Metal GEMM needs an 8 by 8 threadgroup");
                [enc dispatchThreadgroups:MTLSizeMake((j.m+7)/8,(j.n+7)/8,1)
                    threadsPerThreadgroup:MTLSizeMake(8,8,1)];
            } else {
                NSUInteger group=std::min(pipe.threadExecutionWidth,pipe.maxTotalThreadsPerThreadgroup);
                if(!group) throw std::runtime_error("Unknown Metal threadgroup size");
                [enc dispatchThreadgroups:MTLSizeMake((uint64_t(j.count)+group-1)/group,1,1)
                    threadsPerThreadgroup:MTLSizeMake(group,1,1)];
            }
            [enc endEncoding];
        }
        if(out.storageMode==MTLStorageModeManaged) {
            id<MTLBlitCommandEncoder> sync=[cmd blitCommandEncoder];
            if(!sync) throw std::runtime_error("Cannot create Metal synchronization encoder");
            [sync synchronizeResource:out]; [sync endEncoding];
        }
        [cmd commit]; [cmd waitUntilCompleted];
        if(cmd.status!=MTLCommandBufferStatusCompleted)
            throw std::runtime_error("Metal device execution failed: "+stringValue(cmd.error.localizedDescription));
        const auto* data=static_cast<const unsigned char*>(out.contents);
        publishArray(j.output,data,j.bytesOut);
    }
}
}
