#include "array.hpp"
#include <gtest/gtest.h>
using namespace minimat;
TEST(Array, ColumnMajorAndCopyOnWrite){Array a({2,2},{1,2,3,4});Array b=a;b.at(0,0)=9;EXPECT_EQ(a.at(0,0),1);EXPECT_EQ(b.at(0,0),9);EXPECT_EQ(a.at(0,1),3);}
TEST(Array, NDOffset){Array a({2,3,4});a.linear(a.offset({1,2,3}))=7;EXPECT_EQ(a.linear(23),7);}
TEST(Array, Broadcast){Array a({2,1},{1,2}),b({1,3},{10,20,30});auto c=broadcast(a,b,[](double x,double y){return x+y;});EXPECT_EQ(c.shape(),(std::vector<size_t>{2,3}));EXPECT_EQ(c.values(),(std::vector<double>{11,12,21,22,31,32}));}
TEST(Array, Multiply){Array a({2,2},{1,3,2,4}),b({2,1},{5,6});EXPECT_EQ(multiply(a,b).values(),(std::vector<double>{17,39}));}
TEST(Array, SolveAndInverse){Array a({2,2},{4,2,7,6}),b({2,1},{1,0});auto x=solve(a,b);auto check=multiply(a,x);EXPECT_NEAR(check.linear(0),1,1e-12);EXPECT_NEAR(check.linear(1),0,1e-12);auto id=multiply(a,inverse(a));EXPECT_NEAR(id.at(0,0),1,1e-12);EXPECT_NEAR(id.at(1,1),1,1e-12);}
TEST(Array, EigenAndSvd){Array a({2,2},{2,0,0,3});auto e=eig(a);EXPECT_NEAR(e.linear(0),2,1e-12);EXPECT_NEAR(e.linear(1),3,1e-12);auto s=svd(a);EXPECT_NEAR(s.linear(0),3,1e-12);EXPECT_NEAR(s.linear(1),2,1e-12);}

