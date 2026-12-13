#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <cctype>

struct Matrix {
    size_t rows=1, cols=1;
    std::vector<double> data{0}; // column major
    Matrix()=default;
    Matrix(size_t r,size_t c):rows(r),cols(c),data(r*c,0){}
    explicit Matrix(double x):data{x}{}
    double& at(size_t r,size_t c){return data.at(c*rows+r);}
    double at(size_t r,size_t c) const{return data.at(c*rows+r);}
    bool scalar() const{return rows==1&&cols==1;}
};
static Matrix elementwise(const Matrix&a,const Matrix&b,char op){
    if(a.rows!=b.rows&&!a.scalar()&&!b.scalar()) throw std::runtime_error("row dimensions disagree");
    if(a.cols!=b.cols&&!a.scalar()&&!b.scalar()) throw std::runtime_error("column dimensions disagree");
    Matrix out(std::max(a.rows,b.rows),std::max(a.cols,b.cols));
    for(size_t c=0;c<out.cols;++c) for(size_t r=0;r<out.rows;++r){
        double x=a.at(a.scalar()?0:r,a.scalar()?0:c),y=b.at(b.scalar()?0:r,b.scalar()?0:c);
        out.at(r,c)=op=='+'?x+y:op=='-'?x-y:op=='*'?x*y:x/y;
    }
    return out;
}
static Matrix multiply(const Matrix&a,const Matrix&b){
    if(a.scalar()||b.scalar())return elementwise(a,b,'*');
    if(a.cols!=b.rows)throw std::runtime_error("matrix dimensions disagree for multiplication");
    Matrix out(a.rows,b.cols);
    for(size_t c=0;c<b.cols;++c)for(size_t k=0;k<a.cols;++k)for(size_t r=0;r<a.rows;++r)
        out.at(r,c)+=a.at(r,k)*b.at(k,c);
    return out;
}
struct Token {std::string text;};
static std::vector<Token> lex(const std::string&s){
    std::vector<Token> v;
    for(size_t i=0;i<s.size();){
        if(std::isspace((unsigned char)s[i])){++i;continue;}
        if(s[i]=='%')break;
        size_t j=i;
        if(std::isdigit((unsigned char)s[i])||s[i]=='.'){
            ++j;while(j<s.size()&&(std::isdigit((unsigned char)s[j])||s[j]=='.'))++j;
        }else if(std::isalpha((unsigned char)s[i])||s[i]=='_'){
            ++j;while(j<s.size()&&(std::isalnum((unsigned char)s[j])||s[j]=='_'))++j;
        }else ++j;
        v.push_back({s.substr(i,j-i)});i=j;
    }
    v.push_back({"<end>"});return v;
}
class Parser {
    std::vector<Token> t;size_t p=0;std::map<std::string,Matrix>&vars;
    std::string peek()const{return t[p].text;}
    bool eat(const std::string&s){if(peek()==s){++p;return true;}return false;}
    void need(const std::string&s){if(!eat(s))throw std::runtime_error("expected '"+s+"', got '"+peek()+"'");}
    Matrix primary(){
        if(eat("-"))return elementwise(Matrix(0),primary(),'-');
        if(eat("(")){auto x=expr();need(")");return x;}
        if(eat("[")){
            std::vector<std::vector<double>> rows(1);
            while(peek()!="]"){
                auto x=expr();if(!x.scalar())throw std::runtime_error("matrix entries must be scalars");
                rows.back().push_back(x.data[0]);
                if(eat(";")){rows.emplace_back();continue;}
                if(eat(","))continue;
                if(peek()!="]")throw std::runtime_error("expected ',' or ';' in matrix literal");
            }
            need("]");if(rows.back().empty())throw std::runtime_error("empty matrix row");
            size_t n=rows[0].size();Matrix m(rows.size(),n);
            for(size_t r=0;r<rows.size();++r){if(rows[r].size()!=n)throw std::runtime_error("ragged matrix");for(size_t c=0;c<n;++c)m.at(r,c)=rows[r][c];}
            return m;
        }
        std::string s=peek();
        if(std::isdigit((unsigned char)s[0])||s[0]=='.'){++p;return Matrix(std::stod(s));}
        if(std::isalpha((unsigned char)s[0])||s[0]=='_'){
            ++p;auto it=vars.find(s);if(it==vars.end())throw std::runtime_error("undefined variable: "+s);
            Matrix x=it->second;
            if(eat("(")){auto index=expr();need(")");if(!index.scalar())throw std::runtime_error("scalar index required");
                double n=index.data[0];if(n<1||std::floor(n)!=n||n>x.data.size())throw std::runtime_error("index out of bounds");return Matrix(x.data[(size_t)n-1]);}
            return x;
        }
        throw std::runtime_error("unexpected token: "+s);
    }
    Matrix term(){auto x=primary();while(peek()=="*"||peek()=="/"){auto op=peek();++p;auto y=primary();if(op=="*")x=multiply(x,y);else {if(!y.scalar())throw std::runtime_error("division needs scalar divisor");x=elementwise(x,y,'/');}}return x;}
    Matrix add(){auto x=term();while(peek()=="+"||peek()=="-"){auto op=peek();++p;x=elementwise(x,term(),op[0]);}return x;}
    Matrix expr(){auto x=add();if(eat(":")){auto end=add();double step=1;if(eat(":")){step=end.data[0];end=add();}if(!x.scalar()||!end.scalar()||step==0)throw std::runtime_error("invalid range");std::vector<double> values;for(double n=x.data[0];step>0?n<=end.data[0]+1e-12:n>=end.data[0]-1e-12;n+=step){values.push_back(n);if(values.size()>1000000)throw std::runtime_error("range too large");}Matrix out(1,values.size());out.data=values;return out;}return x;}
public:
    Parser(std::string line,std::map<std::string,Matrix>&v):t(lex(line)),vars(v){}
    Matrix run(){
        if(t.size()>2&&t[1].text=="="){std::string name=t[0].text;p=2;auto x=expr();eat(";");need("<end>");vars[name]=x;return x;}
        auto x=expr();eat(";");need("<end>");return x;
    }
};
static void print(const Matrix&m){
    for(size_t r=0;r<m.rows;++r){for(size_t c=0;c<m.cols;++c){if(c)std::cout<<" ";std::cout<<m.at(r,c);}std::cout<<'\n';}
}
int main(int argc,char**argv){
    std::ifstream file;if(argc>1){file.open(argv[1]);if(!file){std::cerr<<"cannot open file\n";return 1;}}
    std::istream& in=argc>1?static_cast<std::istream&>(file):std::cin;
    std::map<std::string,Matrix> vars;std::string line;size_t number=0;
    while(std::getline(in,line)){++number;if(line.find_first_not_of(" \t\r\n")==std::string::npos||line.find_first_not_of(" \t")==line.find('%'))continue;
        try{auto value=Parser(line,vars).run();if(line[line.find_last_not_of(" \t\r\n")]!=';')print(value);}
        catch(const std::exception&e){std::cerr<<"line "<<number<<": "<<e.what()<<'\n';return 1;}
    }
}

