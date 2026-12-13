#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <cctype>
#include <functional>
#include "array.hpp"

using Matrix=minimat::Array;
static Matrix elementwise(const Matrix&a,const Matrix&b,char op){
    return minimat::broadcast(a,b,[&](double x,double y){return op=='+'?x+y:op=='-'?x-y:op=='*'?x*y:x/y;});
}
struct Token {std::string text;};
static std::vector<Token> lex(const std::string&s){
    std::vector<Token> v;
    for(size_t i=0;i<s.size();){
        if(std::isspace((unsigned char)s[i])){++i;continue;}
        if(s[i]=='%')break;
        size_t j=i;
        if(std::isdigit((unsigned char)s[i])||(s[i]=='.'&&i+1<s.size()&&std::isdigit((unsigned char)s[i+1]))){
            ++j;while(j<s.size()&&(std::isdigit((unsigned char)s[j])||s[j]=='.'))++j;
        }else if(std::isalpha((unsigned char)s[i])||s[i]=='_'){
            ++j;while(j<s.size()&&(std::isalnum((unsigned char)s[j])||s[j]=='_'))++j;
        }else if(j+1<s.size()&&((s[j]=='.'&&s[j+1]=='*')||(s[j]=='='&&s[j+1]=='=')||(s[j]=='~'&&s[j+1]=='=')||(s[j]=='<'&&s[j+1]=='=')||(s[j]=='>'&&s[j+1]=='=')))j+=2;
        else ++j;
        v.push_back({s.substr(i,j-i)});i=j;
    }
    v.push_back({"<end>"});return v;
}
class Parser {
    std::vector<Token> t;size_t p=0;std::map<std::string,Matrix>&vars;
    std::function<Matrix(const std::string&,const std::vector<Matrix>&)> user_function;
    std::string peek()const{return t[p].text;}
    bool eat(const std::string&s){if(peek()==s){++p;return true;}return false;}
    void need(const std::string&s){if(!eat(s))throw std::runtime_error("expected '"+s+"', got '"+peek()+"'");}
    static size_t dimension(const Matrix&x){if(!x.scalar()||x.linear(0)<0||std::floor(x.linear(0))!=x.linear(0))throw std::runtime_error("dimension must be a nonnegative integer");return (size_t)x.linear(0);}
    Matrix builtin(const std::string&name,std::vector<Matrix> args){
        if(name=="zeros"||name=="ones"||name=="eye"){
            if(args.empty()||args.size()>2)throw std::runtime_error("invalid dimensions");
            size_t r=dimension(args[0]),c=args.size()==2?dimension(args[1]):r;
            if(name=="eye"){if(r!=c)throw std::runtime_error("eye requires equal dimensions");return minimat::eye(r);}
            return name=="zeros"?minimat::zeros(r,c):minimat::ones(r,c);
        }
        if(args.size()!=1)throw std::runtime_error(name+" requires one argument");
        auto a=args[0];
        if(name=="sum")return minimat::sum(a);
        if(name=="inv")return minimat::inverse(a);
        if(name=="eig")return minimat::eig(a);
        if(name=="svd")return minimat::svd(a);
        if(name=="diag")return minimat::diag(a);
        if(name=="size"){Matrix out({1,a.shape().size()});for(size_t i=0;i<a.shape().size();++i)out.linear(i)=a.shape()[i];return out;}
        if(name=="numel")return Matrix((double)a.size());
        if(name=="reshape")throw std::runtime_error("reshape requires dimensions");
        if(name=="transpose")return a.transpose();
        if(name=="abs")return minimat::broadcast(a,Matrix(0),[](double x,double){return std::abs(x);});
        if(name=="sqrt")return minimat::broadcast(a,Matrix(0),[](double x,double){return std::sqrt(x);});
        if(user_function)return user_function(name,args);
        throw std::runtime_error("undefined function: "+name);
    }
    Matrix primary(){
        if(eat("-"))return elementwise(Matrix(0),primary(),'-');
        if(eat("(")){auto x=expr();need(")");return x;}
        if(eat("[")){
            std::vector<std::vector<double>> rows(1);
            while(peek()!="]"){
                auto x=expr();if(!x.scalar())throw std::runtime_error("matrix entries must be scalars");
                rows.back().push_back(x.linear(0));
                if(eat(";")){rows.emplace_back();continue;}
                if(eat(","))continue;
                if(peek()!="]")throw std::runtime_error("expected ',' or ';' in matrix literal");
            }
            need("]");if(rows.back().empty())throw std::runtime_error("empty matrix row");
            size_t n=rows[0].size();Matrix m({rows.size(),n});
            for(size_t r=0;r<rows.size();++r){if(rows[r].size()!=n)throw std::runtime_error("ragged matrix");for(size_t c=0;c<n;++c)m.at(r,c)=rows[r][c];}
            return m;
        }
        std::string s=peek();
        if(std::isdigit((unsigned char)s[0])||s[0]=='.'){++p;return Matrix(std::stod(s));}
        if(std::isalpha((unsigned char)s[0])||s[0]=='_'){
            ++p;
            if(eat("{")){auto index=expr();need("}");if(!user_function)throw std::runtime_error("cell access unavailable");return user_function("@cell:"+s,{index});}
            if(peek()=="("&&vars.find(s)==vars.end()){
                ++p;std::vector<Matrix> args;if(peek()!=")"){do{args.push_back(expr());}while(eat(","));}need(")");
                if(s=="reshape"){if(args.size()<2)throw std::runtime_error("reshape requires dimensions");std::vector<size_t> shape;for(size_t i=1;i<args.size();++i)shape.push_back(dimension(args[i]));return args[0].reshape(shape);}
                return builtin(s,args);
            }
            auto it=vars.find(s);if(it==vars.end())throw std::runtime_error("undefined variable: "+s);
            Matrix x=it->second;
            if(eat("(")){auto index=expr();need(")");Matrix out({1,index.size()});
                bool logical=index.size()==x.size();for(double v:index.values())if(v!=0&&v!=1)logical=false;
                std::vector<double> selected;
                for(size_t i=0;i<index.size();++i){double n=logical?(double)i+1:index.linear(i);if(logical&&index.linear(i)==0)continue;
                    if(n<1||std::floor(n)!=n||n>x.size())throw std::runtime_error("index out of bounds");
                    selected.push_back(x.linear((size_t)n-1));}
                return Matrix({1,selected.size()},selected);}
            return x;
        }
        throw std::runtime_error("unexpected token: "+s);
    }
    Matrix term(){auto x=primary();while(peek()=="*"||peek()=="/"||peek()==".*"||peek()=="\\"){auto op=peek();++p;auto y=primary();if(op=="*")x=minimat::multiply(x,y);else if(op==".*")x=elementwise(x,y,'*');else if(op=="\\")x=minimat::solve(x,y);else {if(!y.scalar())throw std::runtime_error("division needs scalar divisor");x=elementwise(x,y,'/');}}return x;}
    Matrix add(){auto x=term();while(peek()=="+"||peek()=="-"){auto op=peek();++p;x=elementwise(x,term(),op[0]);}return x;}
    Matrix expr(){auto x=add();if(eat(":")){auto end=add();double step=1;if(eat(":")){step=end.linear(0);end=add();}if(!x.scalar()||!end.scalar()||step==0)throw std::runtime_error("invalid range");std::vector<double> values;for(double n=x.linear(0);step>0?n<=end.linear(0)+1e-12:n>=end.linear(0)-1e-12;n+=step){values.push_back(n);if(values.size()>1000000)throw std::runtime_error("range too large");}x=Matrix({1,values.size()},values);}
        if(peek()=="=="||peek()=="~="||peek()=="<"||peek()==">"||peek()=="<="||peek()==">="){auto op=peek();++p;auto y=add();x=minimat::broadcast(x,y,[&](double a,double b){return (double)(op=="=="?a==b:op=="~="?a!=b:op=="<"?a<b:op==">"?a>b:op=="<="?a<=b:a>=b);});}return x;}
public:
    Parser(std::string line,std::map<std::string,Matrix>&v,std::function<Matrix(const std::string&,const std::vector<Matrix>&)> fn={}):t(lex(line)),vars(v),user_function(std::move(fn)){}
    Matrix run(){
        if(t.size()>4&&t[1].text=="("){
            size_t close=2;while(close<t.size()&&t[close].text!=")")++close;
            if(close+1<t.size()&&t[close+1].text=="="){
                auto it=vars.find(t[0].text);if(it==vars.end())throw std::runtime_error("undefined variable: "+t[0].text);
                p=2;auto indices=expr();need(")");need("=");auto rhs=expr();eat(";");need("<end>");
                bool logical=indices.size()==it->second.size();for(double v:indices.values())if(v!=0&&v!=1)logical=false;
                std::vector<size_t> positions;for(size_t i=0;i<indices.size();++i){if(logical&&indices.linear(i)==0)continue;double n=logical?(double)i+1:indices.linear(i);
                    if(n<1||std::floor(n)!=n||n>it->second.size())throw std::runtime_error("index out of bounds");
                    positions.push_back((size_t)n-1);}
                if(!rhs.scalar()&&rhs.size()!=positions.size())throw std::runtime_error("indexed assignment size mismatch");
                for(size_t i=0;i<positions.size();++i)it->second.linear(positions[i])=rhs.linear(rhs.scalar()?0:i);
                return it->second;
            }
        }
        if(t.size()>2&&t[1].text=="="){std::string name=t[0].text;p=2;auto x=expr();eat(";");need("<end>");vars[name]=x;return x;}
        auto x=expr();eat(";");need("<end>");return x;
    }
};
static void print(const Matrix&m){
    for(size_t r=0;r<m.rows();++r){for(size_t c=0;c<m.cols();++c){if(c)std::cout<<" ";std::cout<<m.at(r,c);}std::cout<<'\n';}
}
static std::string trim(std::string s){auto a=s.find_first_not_of(" \t\r\n"),b=s.find_last_not_of(" \t\r\n");return a==std::string::npos?"":s.substr(a,b-a+1);}
static bool begins(const std::string&s,const std::string&word){return s==word||(s.size()>word.size()&&s.compare(0,word.size(),word)==0&&std::isspace((unsigned char)s[word.size()]));}
class Runner {
    struct Function {std::string output;std::vector<std::string> params;size_t first,last;};
    std::vector<std::string> lines;
    std::map<std::string,Function> functions;
    std::map<std::string,Matrix> globals;
    std::map<std::string,std::vector<Matrix>> cells;
    size_t depth=0;
    std::pair<size_t,size_t> boundaries(size_t first,size_t limit){
        size_t nesting=0,otherwise=limit;
        for(size_t i=first+1;i<limit;++i){auto s=trim(lines[i]);
            if(begins(s,"if")||begins(s,"for")||begins(s,"while")||begins(s,"function"))++nesting;
            else if(s=="end"){if(nesting==0)return {otherwise,i};--nesting;}
            else if(s=="else"&&nesting==0)otherwise=i;
        }
        throw std::runtime_error("missing end for block at line "+std::to_string(first+1));
    }
    Matrix expression(const std::string&s,std::map<std::string,Matrix>&env){
        return Parser(s,env,[&](const std::string&name,const std::vector<Matrix>&args){
            if(name.rfind("@cell:",0)==0){auto it=cells.find(name.substr(6));if(it==cells.end())throw std::runtime_error("undefined cell array: "+name.substr(6));
                double index=args[0].linear(0);if(!args[0].scalar()||index<1||std::floor(index)!=index||index>it->second.size())throw std::runtime_error("cell index out of bounds");return it->second[(size_t)index-1];}
            return call(name,args);
        }).run();
    }
    Matrix call(const std::string&name,const std::vector<Matrix>&args){
        auto it=functions.find(name);if(it==functions.end())throw std::runtime_error("undefined function: "+name);
        auto&f=it->second;if(args.size()!=f.params.size())throw std::runtime_error("argument count mismatch for "+name);
        if(++depth>64)throw std::runtime_error("function recursion limit exceeded");
        std::map<std::string,Matrix> local;for(size_t i=0;i<args.size();++i)local[f.params[i]]=args[i];
        try{execute(f.first,f.last,local,false);if(!local.count(f.output))throw std::runtime_error("function output not assigned: "+f.output);auto result=local.at(f.output);--depth;return result;}
        catch(...){--depth;throw;}
    }
    void execute(size_t first,size_t last,std::map<std::string,Matrix>&env,bool show){
        for(size_t i=first;i<last;++i){auto s=trim(lines[i]);if(s.empty()||s[0]=='%')continue;
            try{
                if(begins(s,"function")){
                    auto [otherwise,end]=boundaries(i,last);(void)otherwise;
                    auto header=trim(s.substr(8));auto eq=header.find('='),open=header.find('('),close=header.find(')');
                    if(eq==std::string::npos||open==std::string::npos||close==std::string::npos)throw std::runtime_error("invalid function header");
                    Function f;f.output=trim(header.substr(0,eq));auto name=trim(header.substr(eq+1,open-eq-1));
                    std::stringstream params(header.substr(open+1,close-open-1));std::string param;
                    while(std::getline(params,param,','))f.params.push_back(trim(param));
                    f.first=i+1;f.last=end;functions[name]=f;i=end;continue;
                }
                if(begins(s,"if")){
                    auto [otherwise,end]=boundaries(i,last);auto cond=expression(trim(s.substr(2)),env);
                    if(!cond.scalar())throw std::runtime_error("if requires scalar condition");
                    if(cond.linear(0)!=0)execute(i+1,otherwise==last?end:otherwise,env,show);
                    else if(otherwise!=last)execute(otherwise+1,end,env,show);
                    i=end;continue;
                }
                if(begins(s,"for")){
                    auto [otherwise,end]=boundaries(i,last);(void)otherwise;auto body=trim(s.substr(3));auto eq=body.find('=');
                    if(eq==std::string::npos)throw std::runtime_error("invalid for header");
                    auto name=trim(body.substr(0,eq));auto values=expression(trim(body.substr(eq+1)),env);
                    for(double value:values.values()){env[name]=Matrix(value);execute(i+1,end,env,show);}i=end;continue;
                }
                if(begins(s,"while")){
                    auto [otherwise,end]=boundaries(i,last);(void)otherwise;size_t iterations=0;
                    while(true){auto cond=expression(trim(s.substr(5)),env);if(!cond.scalar())throw std::runtime_error("while requires scalar condition");if(cond.linear(0)==0)break;
                        if(++iterations>1000000)throw std::runtime_error("while iteration limit exceeded");
                        execute(i+1,end,env,show);}i=end;continue;
                }
                if(s=="else"||s=="end")throw std::runtime_error("unexpected block delimiter");
                auto equal=s.find('=');
                if(equal!=std::string::npos){auto name=trim(s.substr(0,equal)),rhs=trim(s.substr(equal+1));
                    if(rhs.size()>=2&&rhs.front()=='{'&&(rhs.back()=='}'||(rhs.back()==';'&&rhs[rhs.size()-2]=='}'))){
                        if(rhs.back()==';')rhs.pop_back();
                        std::vector<Matrix> entries;std::string part;int bracket=0,paren=0;
                        for(size_t j=1;j<rhs.size()-1;++j){char ch=rhs[j];if(ch=='[')++bracket;if(ch==']')--bracket;if(ch=='(')++paren;if(ch==')')--paren;
                            if(ch==','&&bracket==0&&paren==0){entries.push_back(expression(trim(part),env));part.clear();}else part+=ch;}
                        if(!trim(part).empty())entries.push_back(expression(trim(part),env));
                        cells[name]=entries;continue;
                    }
                }
                auto result=expression(s,env);if(show&&s.back()!=';')print(result);
            }catch(const std::exception&e){throw std::runtime_error("line "+std::to_string(i+1)+": "+e.what());}
        }
    }
public:
    explicit Runner(std::istream&in){std::string line;while(std::getline(in,line))lines.push_back(line);}
    void run(){execute(0,lines.size(),globals,true);}
};
int main(int argc,char**argv){
    std::ifstream file;if(argc>1){file.open(argv[1]);if(!file){std::cerr<<"cannot open file\n";return 1;}}
    std::istream&in=argc>1?static_cast<std::istream&>(file):std::cin;
    try{Runner(in).run();}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}

