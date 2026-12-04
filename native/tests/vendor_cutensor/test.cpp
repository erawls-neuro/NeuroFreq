#include "../../vendor/nf_vendor.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
using namespace nfvendor;
template<class T> void check(const std::string& id,Precision precision) {
    std::vector<T> a(2*5*3),out(a.size()),expected(a.size());
    for(std::size_t i=0;i<a.size();++i)a[i]=static_cast<T>(0.125*(static_cast<int>(i)-10));
    for(std::size_t k=0;k<3;++k)for(std::size_t j=0;j<5;++j)for(std::size_t i=0;i<2;++i)
        expected[k+3*(i+2*j)]=a[i+2*(j+5*k)];
    Permutation job{precision,{2,5,3,1},{2,0,3,1},a.data(),out.data(),1e7};
    cutensor_permute(id,job);assert(out==expected);
    auto reject=[&](){try {cutensor_permute(id,job);} catch(const std::exception&){return true;}return false;};
    job.budgetBytes=2*sizeof(T)*a.size()-1;assert(reject());job.budgetBytes=1e7;
    for(T v:{-T(0),std::numeric_limits<T>::denorm_min(),std::numeric_limits<T>::infinity(),std::numeric_limits<T>::quiet_NaN()}){
        a[0]=v;assert(reject());
    }
    a[0]=0;job.order={0,0,2,3};assert(reject());
}
int main(){
    const auto rows=cutensor_devices();assert(rows.size()==2);
    check<float>(rows[0].id,Precision::single);check<double>(rows[1].id,Precision::dbl);
    setenv("CUDA_VISIBLE_DEVICES","",1);assert(cutensor_devices().empty());
}
