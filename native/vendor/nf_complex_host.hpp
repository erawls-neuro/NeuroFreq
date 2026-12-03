// Contiguous complex samples used at vendor C interfaces. MATLAB/Octave
// data supplied to the native adapter can have separate real/imaginary planes.
#ifndef NF_COMPLEX_HOST_HPP
#define NF_COMPLEX_HOST_HPP
#include <cstddef>
namespace nfvendor {
template<class T> struct alignas(2*sizeof(T)) Pair {
    T x,y;
    Pair(T real=T(0),T imaginary=T(0)):x(real),y(imaginary) {}
};
template<class T> inline void pack_planes(const void* real,const void* imaginary,
                                          Pair<T>* packed,std::size_t count) {
    static_assert(sizeof(Pair<T>)==2*sizeof(T),"Unsupported complex scalar layout");
    const T* r=static_cast<const T*>(real);
    const T* i=static_cast<const T*>(imaginary);
    for(std::size_t j=0;j<count;++j) packed[j]={r[j],i?i[j]:T(0)};
}
template<class T> inline void unpack_planes(const Pair<T>* packed,void* real,void* imaginary,
                                            std::size_t count,T scale) {
    T* r=static_cast<T*>(real); T* i=static_cast<T*>(imaginary);
    for(std::size_t j=0;j<count;++j) {r[j]=packed[j].x*scale; i[j]=packed[j].y*scale;}
}
}
#endif
