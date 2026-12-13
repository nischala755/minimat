#pragma once
#include <algorithm>
#include <cmath>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>
#ifdef MINIMAT_USE_BLAS
extern "C" void dgemm_(const char*,const char*,const int*,const int*,const int*,const double*,const double*,const int*,const double*,const int*,const double*,double*,const int*);
#endif
#ifdef MINIMAT_USE_LAPACK
extern "C" void dgesv_(const int*,const int*,double*,const int*,int*,double*,const int*,int*);
extern "C" void dsyev_(const char*,const char*,const int*,double*,const int*,double*,double*,const int*,int*);
extern "C" void dgesvd_(const char*,const char*,const int*,const int*,double*,const int*,double*,double*,const int*,double*,const int*,double*,const int*,int*);
#endif

namespace minimat {
// Dense, column-major N-dimensional numeric array. Copies share storage until mutation.
class Array {
    std::vector<size_t> shape_;
    std::shared_ptr<std::vector<double>> data_;
    static size_t count(const std::vector<size_t>& s) {
        if(s.empty()) return 1;
        return std::accumulate(s.begin(),s.end(),size_t{1},std::multiplies<size_t>{});
    }
    void detach() { if(!data_.unique()) data_=std::make_shared<std::vector<double>>(*data_); }
public:
    Array():shape_{1,1},data_(std::make_shared<std::vector<double>>(1,0)){}
    explicit Array(double x):shape_{1,1},data_(std::make_shared<std::vector<double>>(1,x)){}
    explicit Array(std::vector<size_t> shape):shape_(std::move(shape)),data_(std::make_shared<std::vector<double>>(count(shape_),0)) {
        if(shape_.empty()) shape_={1,1};
    }
    Array(std::vector<size_t> shape,std::vector<double> values):shape_(std::move(shape)),data_(std::make_shared<std::vector<double>>(std::move(values))) {
        if(count(shape_)!=data_->size()) throw std::runtime_error("array data size mismatch");
    }
    const std::vector<size_t>& shape() const {return shape_;}
    size_t size() const {return data_->size();}
    size_t rows() const {return shape_[0];}
    size_t cols() const {return shape_.size()>1?shape_[1]:1;}
    bool scalar() const {return size()==1;}
    const std::vector<double>& values() const {return *data_;}
    double linear(size_t i) const {return data_->at(i);}
    double& linear(size_t i) {detach();return data_->at(i);}
    size_t offset(const std::vector<size_t>& idx) const {
        if(idx.size()!=shape_.size()) throw std::runtime_error("index rank mismatch");
        size_t stride=1,out=0;
        for(size_t d=0;d<idx.size();++d){if(idx[d]>=shape_[d])throw std::runtime_error("index out of bounds");out+=idx[d]*stride;stride*=shape_[d];}
        return out;
    }
    double at(size_t r,size_t c) const {if(r>=rows()||c>=cols())throw std::runtime_error("index out of bounds");return linear(c*rows()+r);}
    double& at(size_t r,size_t c) {if(r>=rows()||c>=cols())throw std::runtime_error("index out of bounds");return linear(c*rows()+r);}
    Array reshape(std::vector<size_t> s) const {if(count(s)!=size())throw std::runtime_error("reshape size mismatch");Array a=*this;a.shape_=std::move(s);return a;}
    Array transpose() const {if(shape_.size()!=2)throw std::runtime_error("transpose requires a matrix");Array out({cols(),rows()});for(size_t c=0;c<cols();++c)for(size_t r=0;r<rows();++r)out.at(c,r)=at(r,c);return out;}
};

inline std::vector<size_t> broadcast_shape(const Array& a,const Array& b){
    size_t rank=std::max(a.shape().size(),b.shape().size());std::vector<size_t> out(rank,1);
    for(size_t d=0;d<rank;++d){size_t x=d<a.shape().size()?a.shape()[d]:1,y=d<b.shape().size()?b.shape()[d]:1;
        if(x!=y&&x!=1&&y!=1)throw std::runtime_error("broadcast dimensions disagree");
        out[d]=(x==1?y:y==1?x:x);}
    return out;
}
template<class F> Array broadcast(const Array& a,const Array& b,F f){
    auto shape=broadcast_shape(a,b);Array out(shape);
    for(size_t i=0;i<out.size();++i){size_t rem=i,ia=0,ib=0,sa=1,sb=1;
        for(size_t d=0;d<shape.size();++d){size_t index=rem%shape[d];rem/=shape[d];size_t da=d<a.shape().size()?a.shape()[d]:1,db=d<b.shape().size()?b.shape()[d]:1;
            ia+=(da==1?0:index)*sa;ib+=(db==1?0:index)*sb;sa*=da;sb*=db;}
        out.linear(i)=f(a.linear(ia),b.linear(ib));}
    return out;
}
inline Array multiply(const Array&a,const Array&b){
    if(a.scalar()||b.scalar())return broadcast(a,b,[](double x,double y){return x*y;});
    if(a.shape().size()!=2||b.shape().size()!=2||a.cols()!=b.rows())throw std::runtime_error("matrix dimensions disagree");
    Array out({a.rows(),b.cols()});
    if(out.size()==0)return out;
#ifdef MINIMAT_USE_BLAS
    int m=(int)a.rows(),n=(int)b.cols(),k=(int)a.cols();double alpha=1,beta=0;char trans='N';
    dgemm_(&trans,&trans,&m,&n,&k,&alpha,a.values().data(),&m,b.values().data(),&k,&beta,&out.linear(0),&m);
#else
    for(size_t c=0;c<b.cols();++c)for(size_t k=0;k<a.cols();++k)for(size_t r=0;r<a.rows();++r)out.at(r,c)+=a.at(r,k)*b.at(k,c);
#endif
    return out;
}
inline Array solve(Array a,Array b){
    if(a.shape().size()!=2||a.rows()!=a.cols()||b.rows()!=a.rows())throw std::runtime_error("solve dimensions disagree");
    size_t n=a.rows();
#ifdef MINIMAT_USE_LAPACK
    int ni=(int)n,nrhs=(int)b.cols(),info=0;std::vector<int> piv(n);if(n==0)return b;
    dgesv_(&ni,&nrhs,&a.linear(0),&ni,piv.data(),&b.linear(0),&ni,&info);
    if(info!=0)throw std::runtime_error(info>0?"singular matrix":"LAPACK dgesv argument error");
    return b;
#else
    for(size_t k=0;k<n;++k){size_t pivot=k;for(size_t r=k+1;r<n;++r)if(std::abs(a.at(r,k))>std::abs(a.at(pivot,k)))pivot=r;
        if(std::abs(a.at(pivot,k))<1e-14)throw std::runtime_error("singular matrix");
        for(size_t c=k;c<n;++c)std::swap(a.at(k,c),a.at(pivot,c));
        for(size_t c=0;c<b.cols();++c)std::swap(b.at(k,c),b.at(pivot,c));
        for(size_t r=k+1;r<n;++r){double factor=a.at(r,k)/a.at(k,k);for(size_t c=k;c<n;++c)a.at(r,c)-=factor*a.at(k,c);for(size_t c=0;c<b.cols();++c)b.at(r,c)-=factor*b.at(k,c);}}
    Array out({n,b.cols()});for(size_t c=0;c<b.cols();++c)for(size_t i=n;i-->0;){double v=b.at(i,c);for(size_t j=i+1;j<n;++j)v-=a.at(i,j)*out.at(j,c);out.at(i,c)=v/a.at(i,i);}return out;
#endif
}
inline Array inverse(const Array&a){if(a.rows()!=a.cols())throw std::runtime_error("inverse requires square matrix");Array eye({a.rows(),a.cols()});for(size_t i=0;i<a.rows();++i)eye.at(i,i)=1;return solve(a,eye);}
inline Array eye(size_t n){Array out({n,n});for(size_t i=0;i<n;++i)out.at(i,i)=1;return out;}
inline Array zeros(size_t r,size_t c){return Array({r,c});}
inline Array ones(size_t r,size_t c){Array out({r,c});for(size_t i=0;i<out.size();++i)out.linear(i)=1;return out;}
inline Array sum(const Array&a){double x=0;for(double v:a.values())x+=v;return Array(x);}
inline Array sum_dim(const Array&a,size_t dimension){
    if(dimension>=a.shape().size())return a;
    auto shape=a.shape();size_t width=shape[dimension];shape[dimension]=1;Array out(shape);
    size_t stride=1;for(size_t d=0;d<dimension;++d)stride*=a.shape()[d];
    for(size_t i=0;i<a.size();++i){size_t offset=(i/(stride*width))*stride+i%stride;out.linear(offset)+=a.linear(i);}
    return out;
}
inline Array diag(const Array&a){
    if(a.rows()==1||a.cols()==1){Array out({a.size(),a.size()});for(size_t i=0;i<a.size();++i)out.at(i,i)=a.linear(i);return out;}
    Array out({std::min(a.rows(),a.cols()),1});for(size_t i=0;i<out.size();++i)out.linear(i)=a.at(i,i);return out;
}
// Symmetric Jacobi eigenvalue iteration; returns eigenvalues in a column vector.
inline Array eig(const Array&input){
    if(input.rows()!=input.cols())throw std::runtime_error("eig requires square matrix");
    for(size_t c=0;c<input.cols();++c)for(size_t r=0;r<c;++r)if(std::abs(input.at(r,c)-input.at(c,r))>1e-9)throw std::runtime_error("eig currently supports symmetric matrices only");
    Array a=input;size_t n=a.rows();
#ifdef MINIMAT_USE_LAPACK
    if(n==0)return Array({0,1});int ni=(int)n,info=0,lwork=-1;double query;std::vector<double> eigen(n);
    char job='N',triangle='U';dsyev_(&job,&triangle,&ni,&a.linear(0),&ni,eigen.data(),&query,&lwork,&info);
    if(info!=0)throw std::runtime_error("LAPACK dsyev workspace query failed");lwork=std::max(1,(int)query);std::vector<double> work(lwork);
    dsyev_(&job,&triangle,&ni,&a.linear(0),&ni,eigen.data(),work.data(),&lwork,&info);
    if(info!=0)throw std::runtime_error("LAPACK dsyev failed");return Array({n,1},eigen);
#else
    for(size_t iter=0;iter<100*n*n;++iter){size_t p=0,q=0;double largest=0;
        for(size_t j=1;j<n;++j)for(size_t i=0;i<j;++i){double x=std::abs(a.at(i,j));if(x>largest){largest=x;p=i;q=j;}}
        if(largest<1e-12)break;
        if(std::abs(a.at(p,q)-a.at(q,p))>1e-9)throw std::runtime_error("eig fallback supports symmetric matrices only");
        double phi=0.5*std::atan2(2*a.at(p,q),a.at(q,q)-a.at(p,p)),c=std::cos(phi),s=std::sin(phi);
        double app=a.at(p,p),aqq=a.at(q,q),apq=a.at(p,q);
        for(size_t k=0;k<n;++k)if(k!=p&&k!=q){double kp=a.at(k,p),kq=a.at(k,q);a.at(k,p)=a.at(p,k)=c*kp-s*kq;a.at(k,q)=a.at(q,k)=s*kp+c*kq;}
        a.at(p,p)=c*c*app-2*s*c*apq+s*s*aqq;a.at(q,q)=s*s*app+2*s*c*apq+c*c*aqq;a.at(p,q)=a.at(q,p)=0;
    }
    Array out({n,1});for(size_t i=0;i<n;++i)out.linear(i)=a.at(i,i);return out;
#endif
}
inline Array svd(const Array&a){
#ifdef MINIMAT_USE_LAPACK
    int m=(int)a.rows(),n=(int)a.cols(),leading=m,info=0,lwork=-1;Array copy=a;std::vector<double> singular(std::min(m,n));double query,dummy=0;char job='N';
    dgesvd_(&job,&job,&m,&n,&copy.linear(0),&leading,singular.data(),&dummy,&leading,&dummy,&n,&query,&lwork,&info);
    if(info!=0)throw std::runtime_error("LAPACK dgesvd workspace query failed");lwork=std::max(1,(int)query);std::vector<double> work(lwork);
    dgesvd_(&job,&job,&m,&n,&copy.linear(0),&leading,singular.data(),&dummy,&leading,&dummy,&n,work.data(),&lwork,&info);
    if(info!=0)throw std::runtime_error("LAPACK dgesvd failed");return Array({singular.size(),1},singular);
#else
    Array gram=multiply(a.transpose(),a);Array values=eig(gram);for(size_t i=0;i<values.size();++i)values.linear(i)=std::sqrt(std::max(0.0,values.linear(i)));auto sorted=values.values();std::sort(sorted.begin(),sorted.end(),std::greater<double>{});return Array({sorted.size(),1},sorted);
#endif
}
}

