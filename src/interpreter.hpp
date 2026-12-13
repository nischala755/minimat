#pragma once
#include "ast.hpp"
#include "value.hpp"
#include <algorithm>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <ostream>

namespace minimat {
class Interpreter {
    using Scope=std::map<std::string,Value>;
    struct Selection {std::vector<size_t> positions,shape;};
    enum class Flow {Normal,Break,Continue,Return};
    Scope globals;
    std::map<std::string,Stmt> functions;
    std::ostream& output;
    size_t callDepth=0;
    static size_t integer(const Value&v){const auto&a=v.array();if(!a.scalar()||!std::isfinite(a.linear(0))||a.linear(0)<0||std::floor(a.linear(0))!=a.linear(0))throw std::runtime_error("nonnegative integer required");return (size_t)a.linear(0);}
    static double scalar(const Value&v){const auto&a=v.array();if(!a.scalar())throw std::runtime_error("scalar required");return a.linear(0);}
    static Value unary(const std::string&op,const Value&v){const auto&a=v.array();Array out(a.shape());for(size_t i=0;i<a.size();++i){double x=a.linear(i);out.linear(i)=op=="-"?-x:op=="~"?(x==0):x;}return Value(out,op=="~");}
    static Value binary(const std::string&op,const Value&left,const Value&right){
        const auto&a=left.array(),&b=right.array();
        if(op=="*")return multiply(a,b);
        if(op=="\\")return solve(a,b);
        if(op=="^"){size_t power=integer(right);if(a.rows()!=a.cols())throw std::runtime_error("matrix power requires square matrix");Array result=eye(a.rows()),base=a;while(power){if(power&1)result=multiply(result,base);power>>=1;if(power)base=multiply(base,base);}return result;}
        if(op=="/"&&!b.scalar())throw std::runtime_error("division requires scalar divisor");
        auto result=broadcast(a,b,[&](double x,double y)->double{
            if(op=="+")return x+y;
            if(op=="-")return x-y;
            if(op==".*")return x*y;
            if(op=="/"||op=="./")return x/y;
            if(op==".^")return std::pow(x,y);
            if(op=="==")return x==y;
            if(op=="~=")return x!=y;
            if(op=="<")return x<y;
            if(op==">")return x>y;
            if(op=="<=")return x<=y;
            if(op==">=")return x>=y;
            if(op=="&")return x!=0&&y!=0;
            if(op=="|")return x!=0||y!=0;
            throw std::runtime_error("unsupported operator: "+op);
        });
        return Value(result,op=="=="||op=="~="||op=="<"||op==">"||op=="<="||op==">="||op=="&"||op=="|");
    }
    Value literal(const Expr&expr,Scope&scope,bool cell){
        if(cell){size_t rows=expr.rows.size(),cols=rows?expr.rows[0].size():0;std::vector<Value> values(rows*cols);
            for(size_t r=0;r<rows;++r){if(expr.rows[r].size()!=cols)throw std::runtime_error("ragged cell literal");for(size_t c=0;c<cols;++c)values[c*rows+r]=evaluate(*expr.rows[r][c],scope);}
            return std::make_shared<Cell>(std::vector<size_t>{rows,cols},std::move(values));}
        if(expr.rows.empty())return Array({0,0});
        std::vector<std::vector<Array>> blocks;size_t totalRows=0,totalCols=0;
        for(const auto&row:expr.rows){std::vector<Array> parts;size_t height=0,width=0;
            for(const auto&part:row){auto a=evaluate(*part,scope).array();if(a.shape().size()!=2)throw std::runtime_error("matrix literal requires 2-D blocks");
                if(parts.empty())height=a.rows();else if(a.rows()!=height)throw std::runtime_error("matrix literal row heights disagree");width+=a.cols();parts.push_back(a);}
            if(blocks.empty())totalCols=width;else if(width!=totalCols)throw std::runtime_error("matrix literal widths disagree");
            totalRows+=height;blocks.push_back(std::move(parts));}
        Array result({totalRows,totalCols});size_t rowOffset=0;
        for(const auto&row:blocks){size_t colOffset=0;for(const auto&part:row){for(size_t c=0;c<part.cols();++c)for(size_t r=0;r<part.rows();++r)result.at(rowOffset+r,colOffset+c)=part.at(r,c);colOffset+=part.cols();}rowOffset+=row.empty()?0:row[0].rows();}
        return result;
    }
    Selection select(const std::vector<ExprPtr>&args,const std::vector<size_t>&shape,Scope&scope){
        if(args.empty())throw std::runtime_error("index required");
        size_t total=1;for(size_t d:shape)total*=d;
        if(args.size()==1){
            std::vector<size_t> positions;std::vector<size_t> resultShape;
            if(args[0]->kind==ExprKind::All){for(size_t i=0;i<total;++i)positions.push_back(i);return {positions,{total,1}};}
            auto value=evaluate(*args[0],scope,total);const auto&indices=value.array();
            if(value.logical){if(indices.size()!=total)throw std::runtime_error("logical index size mismatch");for(size_t i=0;i<total;++i)if(indices.linear(i)!=0)positions.push_back(i);resultShape={positions.size(),1};}
            else {for(double v:indices.values())positions.push_back(checked_index(v,total));resultShape=indices.shape();}
            return {positions,resultShape};
        }
        if(args.size()!=shape.size())throw std::runtime_error("subscript rank mismatch");
        std::vector<std::vector<size_t>> each(args.size());std::vector<size_t> resultShape;
        for(size_t d=0;d<args.size();++d){
            if(args[d]->kind==ExprKind::All){for(size_t i=0;i<shape[d];++i)each[d].push_back(i);}
            else {auto v=evaluate(*args[d],scope,shape[d]);const auto&indices=v.array();
                if(v.logical){if(indices.size()!=shape[d])throw std::runtime_error("logical subscript size mismatch");for(size_t i=0;i<shape[d];++i)if(indices.linear(i)!=0)each[d].push_back(i);}
                else for(double x:indices.values())each[d].push_back(checked_index(x,shape[d]));}
            resultShape.push_back(each[d].size());
        }
        std::vector<size_t> positions{0};size_t stride=1;
        for(size_t d=0;d<each.size();++d){std::vector<size_t> next;for(size_t idx:each[d])for(size_t base:positions)next.push_back(base+idx*stride);positions=std::move(next);stride*=shape[d];}
        return {positions,resultShape};
    }
    Value index(const Value&base,const Expr&expr,Scope&scope,bool braces){
        if(base.numeric()){
            if(braces)throw std::runtime_error("brace indexing requires cell array");
            auto selection=select(expr.children,base.array().shape(),scope);
            Array result(selection.shape);for(size_t i=0;i<selection.positions.size();++i)result.linear(i)=base.array().linear(selection.positions[i]);return Value(result,base.logical);
        }
        auto selection=select(expr.children,base.cell().shape,scope);
        if(braces){if(selection.positions.size()!=1)throw std::runtime_error("brace indexing requires one cell");return base.cell().values.at(selection.positions[0]);}
        std::vector<Value> values;for(size_t i:selection.positions)values.push_back(base.cell().values.at(i));return std::make_shared<Cell>(selection.shape,std::move(values));
    }
    Value builtin(const std::string&name,const std::vector<Value>&args){
        auto one=[&]()->const Array&{if(args.size()!=1)throw std::runtime_error(name+" expects one argument");return args[0].array();};
        if(name=="zeros"||name=="ones"||name=="eye"){
            if(args.empty())throw std::runtime_error(name+" needs dimensions");
            std::vector<size_t> shape;
            if(args.size()==1&&!args[0].array().scalar()){for(double x:args[0].array().values())shape.push_back(integer(Value(x)));}
            else for(const auto&v:args)shape.push_back(integer(v));
            if(shape.size()==1)shape.push_back(shape[0]);
            if(name=="eye"){if(shape.size()!=2||shape[0]!=shape[1])throw std::runtime_error("eye requires square dimensions");return eye(shape[0]);}
            Array out(shape);if(name=="ones")for(size_t i=0;i<out.size();++i)out.linear(i)=1;return out;
        }
        if(name=="reshape"){if(args.size()<3)throw std::runtime_error("reshape requires at least two dimensions");std::vector<size_t> shape;for(size_t i=1;i<args.size();++i)shape.push_back(integer(args[i]));return args[0].array().reshape(shape);}
        if(name=="size"){
            if(args.empty()||args.size()>2)throw std::runtime_error("size expects one or two arguments");
            const auto&shape=args[0].numeric()?args[0].array().shape():args[0].cell().shape;
            if(args.size()==2){size_t d=integer(args[1]);if(d==0)throw std::runtime_error("dimension must be positive");return (double)(d<=shape.size()?shape[d-1]:1);}
            Array out({1,shape.size()});for(size_t i=0;i<shape.size();++i)out.linear(i)=shape[i];return out;
        }
        if(name=="numel"){if(args.size()!=1)throw std::runtime_error("numel expects one argument");return (double)(args[0].numeric()?args[0].array().size():args[0].cell().values.size());}
        if(name=="length"){const auto&a=one();return (double)*std::max_element(a.shape().begin(),a.shape().end());}
        if(name=="sum"||name=="mean"){
            if(args.empty()||args.size()>2)throw std::runtime_error(name+" expects one or two arguments");
            const auto&a=args[0].array();
            size_t d=0;
            if(args.size()==2){d=integer(args[1]);if(d==0)throw std::runtime_error("dimension must be positive");--d;}
            else while(d+1<a.shape().size()&&a.shape()[d]==1)++d;
            auto result=sum_dim(a,d);if(name=="mean")for(size_t i=0;i<result.size();++i)result.linear(i)/=d<a.shape().size()?a.shape()[d]:1;return result;
        }
        if(name=="prod"){const auto&a=one();double p=1;for(double x:a.values())p*=x;return p;}
        if(name=="min"||name=="max"){const auto&a=one();if(a.size()==0)throw std::runtime_error("empty reduction");return name=="min"?*std::min_element(a.values().begin(),a.values().end()):*std::max_element(a.values().begin(),a.values().end());}
        if(name=="transpose")return one().transpose();
        if(name=="diag")return diag(one());
        if(name=="trace"){auto d=diag(one());return sum(d);}
        if(name=="inv")return inverse(one());
        if(name=="eig")return eig(one());
        if(name=="svd")return svd(one());
        if(name=="abs"||name=="sqrt"){const auto&a=one();Array out(a.shape());for(size_t i=0;i<a.size();++i)out.linear(i)=name=="abs"?std::abs(a.linear(i)):std::sqrt(a.linear(i));return out;}
        if(name=="linspace"){if(args.size()!=3)throw std::runtime_error("linspace expects start, stop, count");size_t n=integer(args[2]);Array out({1,n});double a=scalar(args[0]),b=scalar(args[1]);for(size_t i=0;i<n;++i)out.linear(i)=n==1?b:a+(b-a)*i/(n-1);return out;}
        if(name=="disp"){if(args.size()!=1)throw std::runtime_error("disp expects one argument");output<<display(args[0]);return args[0];}
        throw std::runtime_error("undefined function: "+name);
    }
    Value call(const std::string&name,const std::vector<Value>&args){
        auto it=functions.find(name);if(it==functions.end())return builtin(name,args);
        const Stmt&fn=it->second;if(args.size()!=fn.params.size())throw std::runtime_error("argument count mismatch for "+name);
        if(callDepth>=64)throw std::runtime_error("function recursion limit exceeded");
        ++callDepth;
        Scope local;for(size_t i=0;i<args.size();++i)local[fn.params[i]]=args[i];
        try{execute(fn.body,local,false);auto result=local.find(fn.output);if(result==local.end())throw std::runtime_error("function output not assigned: "+fn.output);auto value=result->second;--callDepth;return value;}
        catch(...){--callDepth;throw;}
    }
    Value evaluate(const Expr&expr,Scope&scope,size_t indexEnd=0){
        switch(expr.kind){
            case ExprKind::Number:return std::stod(expr.text);
            case ExprKind::Name:{if(expr.text=="end"&&indexEnd)return (double)indexEnd;auto it=scope.find(expr.text);if(it==scope.end())throw std::runtime_error("undefined variable: "+expr.text);return it->second;}
            case ExprKind::All:throw std::runtime_error("':' is valid only as an index");
            case ExprKind::Unary:return unary(expr.text,evaluate(*expr.children[0],scope,indexEnd));
            case ExprKind::Binary:{if(expr.text=="&&"||expr.text=="||"){bool a=evaluate(*expr.children[0],scope,indexEnd).truth();if(expr.text=="&&"&&!a)return Value(0.0);if(expr.text=="||"&&a)return Value(1.0);return Value((double)evaluate(*expr.children[1],scope,indexEnd).truth());}
                return binary(expr.text,evaluate(*expr.children[0],scope,indexEnd),evaluate(*expr.children[1],scope,indexEnd));}
            case ExprKind::Range:{double start=scalar(evaluate(*expr.children[0],scope,indexEnd));double step=expr.children.size()==3?scalar(evaluate(*expr.children[1],scope,indexEnd)):1;
                double stop=scalar(evaluate(*expr.children.back(),scope,indexEnd));if(!std::isfinite(start)||!std::isfinite(step)||!std::isfinite(stop)||step==0)throw std::runtime_error("invalid range");
                std::vector<double> values;for(double x=start;step>0?x<=stop+1e-12:x>=stop-1e-12;x+=step){values.push_back(x);if(values.size()>1000000)throw std::runtime_error("range too large");}return Array({1,values.size()},values);}
            case ExprKind::Matrix:return literal(expr,scope,false);
            case ExprKind::Cell:return literal(expr,scope,true);
            case ExprKind::Transpose:return evaluate(*expr.children[0],scope,indexEnd).array().transpose();
            case ExprKind::Call:{auto it=scope.find(expr.text);if(it!=scope.end())return index(it->second,expr,scope,false);
                std::vector<Value> args;for(const auto&x:expr.children)args.push_back(evaluate(*x,scope,indexEnd));return call(expr.text,args);}
            case ExprKind::CellIndex:{auto it=scope.find(expr.text);if(it==scope.end())throw std::runtime_error("undefined cell array: "+expr.text);return index(it->second,expr,scope,true);}
        }
        throw std::runtime_error("invalid expression");
    }
    Value assign(const Stmt&stmt,Scope&scope){
        auto rhs=evaluate(*stmt.rhs,scope);const auto&lhs=*stmt.lhs;
        if(lhs.kind==ExprKind::Name){scope[lhs.text]=rhs;return rhs;}
        auto it=scope.find(lhs.text);if(it==scope.end())throw std::runtime_error("undefined variable: "+lhs.text);
        auto&target=it->second;
        if(lhs.kind==ExprKind::CellIndex){auto positions=select(lhs.children,target.cell().shape,scope).positions;if(positions.size()!=1)throw std::runtime_error("cell content assignment requires one index");target.cell().values.at(positions[0])=rhs;return rhs;}
        if(target.numeric()){
            auto positions=select(lhs.children,target.array().shape(),scope).positions;const auto&source=rhs.array();if(!source.scalar()&&source.size()!=positions.size())throw std::runtime_error("indexed assignment size mismatch");
            for(size_t i=0;i<positions.size();++i)target.array().linear(positions[i])=source.linear(source.scalar()?0:i);
            return rhs;
        }
        if(rhs.numeric())throw std::runtime_error("cell slice assignment requires cells");
        auto positions=select(lhs.children,target.cell().shape,scope).positions;const auto&source=rhs.cell().values;
        if(source.size()!=positions.size())throw std::runtime_error("cell assignment size mismatch");
        for(size_t i=0;i<positions.size();++i)target.cell().values[positions[i]]=source[i];
        return rhs;
    }
    Flow execute(const std::vector<Stmt>&statements,Scope&scope,bool show){
        for(const auto&stmt:statements){
            try{
                if(stmt.kind==StmtKind::Function){functions[stmt.name]=stmt;continue;}
                if(stmt.kind==StmtKind::Break)return Flow::Break;
                if(stmt.kind==StmtKind::Continue)return Flow::Continue;
                if(stmt.kind==StmtKind::Return)return Flow::Return;
                if(stmt.kind==StmtKind::Expression||stmt.kind==StmtKind::Assign){auto value=stmt.kind==StmtKind::Assign?assign(stmt,scope):evaluate(*stmt.lhs,scope);if(show&&!stmt.quiet)output<<display(value);continue;}
                if(stmt.kind==StmtKind::If){auto flow=execute(evaluate(*stmt.rhs,scope).truth()?stmt.body:stmt.other,scope,show);if(flow!=Flow::Normal)return flow;continue;}
                if(stmt.kind==StmtKind::For){auto values=evaluate(*stmt.rhs,scope).array().values();for(double x:values){scope[stmt.name]=Value(x);auto flow=execute(stmt.body,scope,show);if(flow==Flow::Return)return flow;if(flow==Flow::Break)break;}continue;}
                if(stmt.kind==StmtKind::While){size_t count=0;while(evaluate(*stmt.rhs,scope).truth()){if(++count>1000000)throw std::runtime_error("while iteration limit exceeded");auto flow=execute(stmt.body,scope,show);if(flow==Flow::Return)return flow;if(flow==Flow::Break)break;}continue;}
            }catch(const std::exception&e){throw std::runtime_error("line "+std::to_string(stmt.line)+": "+e.what());}
        }
        return Flow::Normal;
    }
public:
    explicit Interpreter(std::ostream&out):output(out){}
    void run(const std::vector<Stmt>&program){auto flow=execute(program,globals,true);if(flow!=Flow::Normal)throw std::runtime_error("break, continue, or return outside a valid block");}
    const Value& get(const std::string&name)const{return globals.at(name);}
};
}

