// Runtime-independent, host-native binary array ABI for the standalone worker.
// Inputs contain only column-major element records. Dimensions, axis order,
// record width and the exact target device travel as separate CLI arguments.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#include <sys/stat.h>
#else
#include <fcntl.h>
#include <unistd.h>
#endif

namespace nf {
struct Job {
    std::string operation, precision, inputA, inputB, output;
    std::uint32_t width=0, count=0, axes=0, m=0, n=0, k=0;
    std::uint32_t bytesA=0, bytesB=0, bytesOut=0;
    // Each output coordinate contributes coordinate * mappedInputStride[axis]
    // to its column-major input index. Support 1 through 16 explicit axes.
    std::array<std::uint32_t,16> outputStride{}, mappedInputStride{};
    bool identity=true;
};

inline std::uint32_t positive32(const std::string& token) {
    if(token.empty() || token.find_first_not_of("0123456789")!=std::string::npos)
        throw std::runtime_error("Expected a positive decimal integer");
    std::uint64_t v=0;
    for(char ch:token) {
        v=10*v+unsigned(ch-'0');
        if(v>UINT32_MAX) throw std::runtime_error("Shape exceeds the worker's 32-bit addressing limit");
    }
    if(!v) throw std::runtime_error("Empty arrays use the host implementation");
    return static_cast<std::uint32_t>(v);
}
inline std::uint32_t product32(std::uint32_t a,std::uint32_t b) {
    if(!a || !b || a>UINT32_MAX/b) throw std::runtime_error("Array exceeds the worker's 32-bit addressing limit");
    return a*b;
}
inline std::vector<std::uint32_t> dimensions(const std::string& text) {
    if(text.empty() || text.back()==',') throw std::runtime_error("Missing dimension");
    std::vector<std::uint32_t> values;
    std::istringstream input(text);
    std::string token;
    while(std::getline(input,token,',')) {
        if(values.size()>=16) throw std::runtime_error("Maximum rank is sixteen");
        values.push_back(positive32(token));
    }
    return values;
}

inline Job parseJob(int argc,char** argv) {
    Job j;
    if(argc<5 || std::string(argv[2])!="--device" || !*argv[3]) throw std::runtime_error("A specific device is required");
    j.operation=argv[4];
    if(j.operation=="permute" && argc==10) {
        j.width=positive32(argv[5]);
        if(j.width!=1 && j.width!=2 && j.width!=4 && j.width!=8 && j.width!=16)
            throw std::runtime_error("Unsupported element width");
        auto dims=dimensions(argv[6]), order=dimensions(argv[7]);
        if(dims.size()!=order.size()) throw std::runtime_error("Dimensions and order must have equal rank");
        j.axes=static_cast<std::uint32_t>(dims.size());
        std::array<std::uint32_t,16> inputStride{};
        std::array<bool,16> seen{};
        std::uint32_t elems=1;
        for(std::size_t d=0;d<dims.size();++d) {
            inputStride[d]=elems;
            elems=product32(elems,dims[d]);
        }
        j.count=elems;
        j.bytesA=j.bytesOut=product32(elems,j.width);
        std::uint32_t stride=1;
        for(std::size_t d=0;d<order.size();++d) {
            auto axis=order[d]-1;
            if(axis>=j.axes || seen[axis]) throw std::runtime_error("Order must be a permutation of the one-based axes");
            seen[axis]=true;
            j.identity=j.identity && axis==d;
            j.outputStride[d]=stride;
            j.mappedInputStride[d]=inputStride[axis];
            stride=product32(stride,dims[axis]);
        }
        j.inputA=argv[8]; j.output=argv[9];
    } else if(j.operation=="gemm" && argc==12) {
        j.precision=argv[5];
        if(j.precision!="single" && j.precision!="double") throw std::runtime_error("GEMM precision must be single or double");
        j.width=j.precision=="single"?4:8;
        j.m=positive32(argv[6]); j.n=positive32(argv[7]); j.k=positive32(argv[8]);
        j.count=product32(j.m,j.n);
        j.bytesA=product32(j.width,product32(j.m,j.k));
        j.bytesB=product32(j.width,product32(j.k,j.n));
        j.bytesOut=product32(j.width,j.count);
        j.inputA=argv[9]; j.inputB=argv[10]; j.output=argv[11];
    } else throw std::runtime_error("Invalid execute operation or argument count");
    return j;
}

inline std::ifstream openArray(const std::string& path,std::uint32_t bytes) {
    std::ifstream in(path,std::ios::binary|std::ios::ate);
    if(!in || in.tellg()!=static_cast<std::streamoff>(bytes)) throw std::runtime_error("Input byte count disagrees with the declared shape");
    in.seekg(0);
    return in;
}
inline std::vector<unsigned char> readArray(const std::string& path,std::uint32_t bytes) {
    auto in=openArray(path,bytes);
    std::vector<unsigned char> data(bytes);
    if(!in.read(reinterpret_cast<char*>(data.data()),bytes) || in.peek()!=std::ifstream::traits_type::eof())
        throw std::runtime_error("Could not read the exact input array");
    return data;
}
inline void publishArray(const std::string& path,const unsigned char* data,std::size_t size) {
    // REFUSE any existing output. The caller uses a unique temporary directory
    // and consumes the file only after success, full byte count and JSON receipt.
#ifdef _WIN32
    int fd=_open(path.c_str(),_O_BINARY|_O_CREAT|_O_EXCL|_O_WRONLY,_S_IREAD|_S_IWRITE);
    if(fd<0) throw std::runtime_error("Output must be a new writable file");
    FILE* f=_fdopen(fd,"wb"); if(!f) _close(fd);
#else
    int fd=open(path.c_str(),O_CREAT|O_EXCL|O_WRONLY,0600);
    if(fd<0) throw std::runtime_error("Output must be a new writable file");
    FILE* f=fdopen(fd,"wb"); if(!f) close(fd);
#endif
    bool complete=false;
    if(f) {
        bool all=std::fwrite(data,1,size,f)==size;
        complete=std::fclose(f)==0 && all;
    }
    if(!complete) { std::remove(path.c_str()); throw std::runtime_error("Incomplete binary output"); }
}

#ifdef NF_HAVE_METAL
std::vector<std::string> metalInventory(const std::string& target);
void executeMetal(const std::string& target,const Job& job);
#endif
}
