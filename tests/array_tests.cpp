#include "array.hpp"
#include <gtest/gtest.h>
using namespace minimat;
TEST(Array, ColumnMajorAndCopyOnWrite){Array a({2,2},{1,2,3,4});Array b=a;b.at(0,0)=9;EXPECT_EQ(a.at(0,0),1);EXPECT_EQ(b.at(0,0),9);EXPECT_EQ(a.at(0,1),3);}
TEST(Array, NDOffset){Array a({2,3,4});a.linear(a.offset({1,2,3}))=7;EXPECT_EQ(a.linear(23),7);}
TEST(Array, Broadcast){Array a({2,1},{1,2}),b({1,3},{10,20,30});auto c=broadcast(a,b,[](double x,double y){return x+y;});EXPECT_EQ(c.shape(),(std::vector<size_t>{2,3}));EXPECT_EQ(c.values(),(std::vector<double>{11,12,21,22,31,32}));}
TEST(Array, Multiply){Array a({2,2},{1,3,2,4}),b({2,1},{5,6});EXPECT_EQ(multiply(a,b).values(),(std::vector<double>{17,39}));}
TEST(Array, SolveAndInverse){Array a({2,2},{4,2,7,6}),b({2,1},{1,0});auto x=solve(a,b);auto check=multiply(a,x);EXPECT_NEAR(check.linear(0),1,1e-12);EXPECT_NEAR(check.linear(1),0,1e-12);auto id=multiply(a,inverse(a));EXPECT_NEAR(id.at(0,0),1,1e-12);EXPECT_NEAR(id.at(1,1),1,1e-12);}
TEST(Array, EigenAndSvd){Array a({2,2},{2,0,0,3});auto e=eig(a);EXPECT_NEAR(e.linear(0),2,1e-12);EXPECT_NEAR(e.linear(1),3,1e-12);auto s=svd(a);EXPECT_NEAR(s.linear(0),3,1e-12);EXPECT_NEAR(s.linear(1),2,1e-12);}

class ArrayProperties : public ::testing::TestWithParam<int> {};
TEST_P(ArrayProperties, CopyOnWrite){int seed=GetParam();Array a({3,4});for(size_t i=0;i<a.size();++i)a.linear(i)=seed+(double)i;Array b=a;size_t index=(size_t)seed%a.size();b.linear(index)=-100-seed;EXPECT_DOUBLE_EQ(a.linear(index),seed+(double)index);EXPECT_DOUBLE_EQ(b.linear(index),-100-seed);}
TEST_P(ArrayProperties, Broadcast){int seed=GetParam();size_t r=1+(size_t)seed%5,c=1+(size_t)seed%7;Array a({r,1}),b({1,c});for(size_t i=0;i<r;++i)a.linear(i)=seed+i;for(size_t j=0;j<c;++j)b.linear(j)=j*2;auto result=broadcast(a,b,[](double x,double y){return x+y;});ASSERT_EQ(result.shape(),(std::vector<size_t>{r,c}));for(size_t j=0;j<c;++j)for(size_t i=0;i<r;++i)EXPECT_DOUBLE_EQ(result.at(i,j),seed+i+j*2);}
TEST_P(ArrayProperties, Multiply){int seed=GetParam();size_t r=1+(size_t)seed%5,k=1+(size_t)seed%4,c=1+(size_t)seed%3;Array a({r,k}),b({k,c});for(size_t i=0;i<a.size();++i)a.linear(i)=1+(seed+i)%7;for(size_t i=0;i<b.size();++i)b.linear(i)=1+(seed+2*i)%5;auto out=multiply(a,b);for(size_t j=0;j<c;++j)for(size_t i=0;i<r;++i){double expected=0;for(size_t h=0;h<k;++h)expected+=a.at(i,h)*b.at(h,j);EXPECT_DOUBLE_EQ(out.at(i,j),expected);}}
TEST_P(ArrayProperties, Solve){int seed=GetParam();size_t n=1+(size_t)seed%7;Array a({n,n}),known({n,1});for(size_t i=0;i<n;++i){a.at(i,i)=n+seed+1;known.linear(i)=i+1;}for(size_t j=0;j<n;++j)for(size_t i=0;i<n;++i)if(i!=j)a.at(i,j)=((i+j+seed)%3)/10.0;auto rhs=multiply(a,known);auto result=solve(a,rhs);for(size_t i=0;i<n;++i)EXPECT_NEAR(result.linear(i),known.linear(i),1e-10);}
TEST_P(ArrayProperties, Reshape){int seed=GetParam();size_t a=1+(size_t)seed%5,b=1+(size_t)seed%7;Array original({a,b});for(size_t i=0;i<original.size();++i)original.linear(i)=i+seed;auto reshaped=original.reshape({b,a});EXPECT_EQ(reshaped.values(),original.values());EXPECT_EQ(reshaped.shape(),(std::vector<size_t>{b,a}));}
TEST_P(ArrayProperties, ColumnMajorIndex){int seed=GetParam();size_t r=1+(size_t)seed%5,c=1+(size_t)seed%6;Array a({r,c});for(size_t j=0;j<c;++j)for(size_t i=0;i<r;++i)a.at(i,j)=100*j+i;for(size_t j=0;j<c;++j)for(size_t i=0;i<r;++i)EXPECT_DOUBLE_EQ(a.linear(j*r+i),100*j+i);}
INSTANTIATE_TEST_SUITE_P(ThirtyShapes,ArrayProperties,::testing::Range(0,30));

