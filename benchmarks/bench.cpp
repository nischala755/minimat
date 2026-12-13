#include "array.hpp"
#include <chrono>
#include <iostream>
#include <string>
#include <vector>
using namespace minimat;
template<class F> void run(const std::string&name,F f){
    volatile double guard=f();std::vector<double> samples;
    for(int repeat=0;repeat<5;++repeat){auto start=std::chrono::steady_clock::now();guard=f();samples.push_back(std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count());}
    (void)guard;std::sort(samples.begin(),samples.end());std::cout<<name<<","<<samples[2]<<"\n";
}
int main(){
    constexpr size_t n=180;Array a({n,n}),b({n,n});for(size_t i=0;i<a.size();++i){a.linear(i)=((i*17)%101)/101.0;b.linear(i)=((i*31)%103)/103.0;}
    for(size_t i=0;i<n;++i)a.at(i,i)+=n;
    std::cout<<"workload,median_ms\n";
    run("matrix_multiply",[&]{return multiply(a,b).linear(0);});
    run("matrix_multiply_repeat",[&]{double x=0;for(int i=0;i<3;++i)x+=multiply(a,b).linear(0);return x;});
    run("elementwise_add",[&]{return broadcast(a,b,[](double x,double y){return x+y;}).linear(0);});
    run("elementwise_multiply",[&]{return broadcast(a,b,[](double x,double y){return x*y;}).linear(0);});
    run("broadcast_row",[&]{return broadcast(a,Array({1,n}),[](double x,double y){return x+y;}).linear(0);});
    run("transpose",[&]{return a.transpose().linear(0);});
    run("copy_on_write",[&]{auto c=a;c.linear(0)=42;return c.linear(0);});
    run("linear_index",[&]{double x=0;for(size_t i=0;i<a.size();i+=7)x+=a.linear(i);return x;});
    run("solve",[&]{return solve(a,Array({n,1})).linear(0);});
    run("inverse",[&]{return inverse(a).linear(0);});
}

