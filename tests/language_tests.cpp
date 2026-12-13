#include "interpreter.hpp"
#include <gtest/gtest.h>
#include <sstream>
using namespace minimat;
class Language : public ::testing::Test {
protected:
    std::ostringstream output;
    Interpreter vm{output};
    void run(const std::string&code){auto ast=AstParser(code).parse();vm.run(ast);}
    const Array& value(const std::string&name){return vm.get(name).array();}
};
TEST_F(Language, BuildsExpressionAst){auto program=AstParser("x = 1 + 2 * 3;\n").parse();ASSERT_EQ(program.size(),1u);ASSERT_EQ(program[0].kind,StmtKind::Assign);ASSERT_EQ(program[0].rhs->kind,ExprKind::Binary);EXPECT_EQ(program[0].rhs->text,"+");EXPECT_EQ(program[0].rhs->children[1]->text,"*");}
TEST_F(Language, ArithmeticPrecedence){run("x = 1 + 2 * 3; y = -2^2; z = (1+2)^2;");EXPECT_DOUBLE_EQ(value("x").linear(0),7);EXPECT_DOUBLE_EQ(value("y").linear(0),-4);EXPECT_DOUBLE_EQ(value("z").linear(0),9);}
TEST_F(Language, RangeAndExponent){run("x = 1:2:9; y = 1e2 + .5;");EXPECT_EQ(value("x").values(),(std::vector<double>{1,3,5,7,9}));EXPECT_DOUBLE_EQ(value("y").linear(0),100.5);}
TEST_F(Language, MatrixConcatenation){run("a=[1,2;3,4]; b=[a,a];");EXPECT_EQ(value("b").shape(),(std::vector<size_t>{2,4}));EXPECT_DOUBLE_EQ(value("b").at(1,3),4);}
TEST_F(Language, MatrixMultiplyAndTranspose){run("a=[1,2;3,4]; b=a'*[5;6];");EXPECT_DOUBLE_EQ(value("b").linear(0),23);EXPECT_DOUBLE_EQ(value("b").linear(1),34);}
TEST_F(Language, BroadcastAndElementwise){run("a=[1;2]+[10,20]; b=a.*2;");EXPECT_EQ(value("b").values(),(std::vector<double>{22,24,42,44}));}
TEST_F(Language, LinearIndexEnd){run("a=[1,2;3,4]; x=a(end); y=a(2:3);");EXPECT_DOUBLE_EQ(value("x").linear(0),4);EXPECT_EQ(value("y").values(),(std::vector<double>{3,2}));}
TEST_F(Language, MatrixIndexAndAssignment){run("a=[1,2;3,4]; a(:,end)=[9;8]; x=a(2,2);");EXPECT_DOUBLE_EQ(value("x").linear(0),8);EXPECT_DOUBLE_EQ(value("a").at(0,1),9);}
TEST_F(Language, LogicalIndexAndAssignment){run("a=[1,2;3,4]; x=a(a>2); a(a>2)=0;");EXPECT_EQ(value("x").values(),(std::vector<double>{3,4}));EXPECT_EQ(value("a").values(),(std::vector<double>{1,0,2,0}));}
TEST_F(Language, CellContentReadWrite){run("c={1,[2,3];4,5}; x=c{1,2}; c{2,1}=9; y=c{2,1};");EXPECT_EQ(value("x").values(),(std::vector<double>{2,3}));EXPECT_DOUBLE_EQ(value("y").linear(0),9);EXPECT_EQ(vm.get("c").cell().shape,(std::vector<size_t>{2,2}));}
TEST_F(Language, CellSlice){run("c={1,2,3}; d=c(1:2); x=d{2};");EXPECT_EQ(vm.get("d").cell().values.size(),2u);EXPECT_DOUBLE_EQ(value("x").linear(0),2);}
TEST_F(Language, FunctionHasLocalScope){run("function y = square(x)\n y=x*x;\nend\na=square(4);");EXPECT_DOUBLE_EQ(value("a").linear(0),16);EXPECT_THROW(vm.get("x"),std::out_of_range);}
TEST_F(Language, ForIfAndWhile){run("s=0;\nfor i=1:5\n if i>2\n s=s+i;\n end\nend\nwhile s<15\n s=s+1;\nend\n");EXPECT_DOUBLE_EQ(value("s").linear(0),15);}
TEST_F(Language, ElseIfBranch){run("x=3;\nif x<2\n y=1;\nelseif x==3\n y=2;\nelse\n y=4;\nend\n");EXPECT_DOUBLE_EQ(value("y").linear(0),2);}
TEST_F(Language, BreakAndContinue){run("s=0;\nfor i=1:9\n if i==3\n continue\n end\n if i==6\n break\n end\n s=s+i;\nend\n");EXPECT_DOUBLE_EQ(value("s").linear(0),12);}
TEST_F(Language, ShapeAndReduction){run("a=reshape(1:6,2,3); s=sum(a,1); m=mean(a,2); r=size(a); n=numel(a);");EXPECT_EQ(value("s").values(),(std::vector<double>{3,7,11}));EXPECT_EQ(value("m").values(),(std::vector<double>{3,4}));EXPECT_EQ(value("r").values(),(std::vector<double>{2,3}));EXPECT_DOUBLE_EQ(value("n").linear(0),6);}
TEST_F(Language, LinearAlgebra){run("a=[4,7;2,6]; b=[1;0]; x=a\\b; y=inv(a); e=eig([2,0;0,3]); s=svd([2,0;0,3]);");EXPECT_NEAR(value("x").linear(0),.6,1e-10);EXPECT_NEAR(value("y").at(1,1),.4,1e-10);EXPECT_NEAR(value("e").linear(0),2,1e-10);EXPECT_NEAR(value("s").linear(0),3,1e-10);}
TEST_F(Language, ReportsUndefinedVariable){EXPECT_THROW(run("x=y+1;"),std::runtime_error);}
TEST_F(Language, RejectsOutOfBoundsIndex){EXPECT_THROW(run("a=[1,2]; x=a(3);"),std::runtime_error);}
TEST_F(Language, RejectsRaggedMatrix){EXPECT_THROW(run("a=[1,2;3];"),std::runtime_error);}
TEST_F(Language, RejectsSingularSolve){EXPECT_THROW(run("a=[1,2;2,4]; x=a\\[1;1];"),std::runtime_error);}
TEST_F(Language, SuppressesSemicolonOutput){run("x=2;\ny=x+3\n");EXPECT_EQ(output.str(),"5\n");}

