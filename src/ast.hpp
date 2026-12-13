#pragma once
#include "lexer.hpp"
#include <memory>
#include <vector>

namespace minimat {
enum class ExprKind {Number,Name,Unary,Binary,Range,Matrix,Cell,Call,CellIndex,All,Transpose};
struct Expr {
    ExprKind kind;
    std::string text;
    std::vector<std::shared_ptr<Expr>> children;
    std::vector<std::vector<std::shared_ptr<Expr>>> rows;
    size_t line=0;
};
using ExprPtr=std::shared_ptr<Expr>;
inline ExprPtr node(ExprKind kind,const std::string&text,size_t line,std::vector<ExprPtr> children={}){auto x=std::make_shared<Expr>();x->kind=kind;x->text=text;x->line=line;x->children=std::move(children);return x;}
enum class StmtKind {Expression,Assign,If,For,While,Function,Break,Continue,Return};
struct Stmt {
    StmtKind kind;
    size_t line=0;
    bool quiet=false;
    std::string name,output;
    std::vector<std::string> params;
    ExprPtr lhs,rhs;
    std::vector<Stmt> body,other;
};
class AstParser {
    std::vector<Token> tokens;size_t pos=0;
    const Token& cur()const{return tokens.at(pos);}
    bool at(const std::string&s)const{return cur().text==s;}
    bool eat(const std::string&s){if(at(s)){++pos;return true;}return false;}
    Token take(){return tokens.at(pos++);}
    void require(const std::string&s){if(!eat(s))throw std::runtime_error("line "+std::to_string(cur().line)+": expected '"+s+"', got '"+cur().text+"'");}
    static bool name(const std::string&s){return !s.empty()&&(std::isalpha((unsigned char)s[0])||s[0]=='_');}
    void skipNewlines(){while(eat("\n")){} }
    bool terminator(){bool quiet=eat(";");if(!quiet&&!at("\n")&&!at("<eof>"))throw std::runtime_error("line "+std::to_string(cur().line)+": expected end of statement");skipNewlines();return quiet;}
    int precedence(const std::string&s)const{
        if(s=="||")return 1;
        if(s=="&&")return 2;
        if(s=="|")return 3;
        if(s=="&")return 4;
        if(s=="=="||s=="~="||s=="<"||s==">"||s=="<="||s==">=")return 5;
        if(s==":")return 6;
        if(s=="+"||s=="-")return 7;
        if(s=="*"||s=="/"||s=="\\"||s==".*"||s=="./")return 8;
        if(s=="^"||s==".^")return 9;
        return -1;
    }
    ExprPtr prefix(){
        auto t=take();
        if(t.text=="+"||t.text=="-"||t.text=="~")return node(ExprKind::Unary,t.text,t.line,{expression(9)});
        if(t.text==":")return node(ExprKind::All,":",t.line);
        if(t.text=="("){auto x=expression();require(")");return x;}
        if(t.text=="["||t.text=="{"){
            auto x=node(t.text=="["?ExprKind::Matrix:ExprKind::Cell,t.text,t.line);std::string close=t.text=="["?"]":"}";
            if(eat(close))return x;
            x->rows.emplace_back();
            while(true){skipNewlines();x->rows.back().push_back(expression());
                if(eat(","))continue;
                if(eat(";")){x->rows.emplace_back();continue;}
                if(eat(close))break;
                throw std::runtime_error("line "+std::to_string(cur().line)+": expected matrix separator or '"+close+"'");
            }
            if(x->rows.back().empty())throw std::runtime_error("empty matrix row");
            return x;
        }
        if(name(t.text))return node(ExprKind::Name,t.text,t.line);
        if(std::isdigit((unsigned char)t.text[0])||t.text[0]=='.')return node(ExprKind::Number,t.text,t.line);
        throw std::runtime_error("line "+std::to_string(t.line)+": unexpected token '"+t.text+"'");
    }
    ExprPtr postfix(ExprPtr x){
        while(true){
            if((at("(")||at("{"))&&x->kind==ExprKind::Name){auto open=take();auto call=node(open.text=="("?ExprKind::Call:ExprKind::CellIndex,x->text,x->line);
                if(!at(open.text=="("?")":"}")){do{call->children.push_back(expression());}while(eat(","));}
                require(open.text=="("?")":"}");x=call;continue;}
            if(at("'")||at(".'")){auto op=take();x=node(ExprKind::Transpose,op.text,op.line,{x});continue;}
            break;
        }
        return x;
    }
    ExprPtr expression(int minPrec=0){
        auto left=postfix(prefix());
        while(true){int prec=precedence(cur().text);if(prec<minPrec)break;auto op=take();auto right=expression(prec+(op.text=="^"||op.text==".^"?0:1));
            if(op.text==":"){
                if(eat(":")){auto end=expression(prec+1);left=node(ExprKind::Range,":",op.line,{left,right,end});}
                else left=node(ExprKind::Range,":",op.line,{left,right});
            }else left=node(ExprKind::Binary,op.text,op.line,{left,right});
        }
        return left;
    }
    std::vector<Stmt> block(const std::vector<std::string>&stops){
        std::vector<Stmt> result;skipNewlines();
        while(!at("<eof>")){bool stop=false;for(const auto&s:stops)if(at(s))stop=true;if(stop)break;result.push_back(statement());skipNewlines();}
        return result;
    }
    Stmt statement(){
        Stmt s;s.line=cur().line;
        if(eat("if")){
            std::vector<std::pair<ExprPtr,std::vector<Stmt>>> branches;
            auto condition=expression();terminator();branches.push_back({condition,block({"elseif","else","end"})});
            while(eat("elseif")){auto next=expression();terminator();branches.push_back({next,block({"elseif","else","end"})});}
            std::vector<Stmt> otherwise;if(eat("else")){terminator();otherwise=block({"end"});}
            require("end");bool quiet=terminator();
            for(size_t i=branches.size();i-->0;){Stmt branch;branch.kind=StmtKind::If;branch.line=branches[i].first->line;branch.quiet=quiet;
                branch.rhs=branches[i].first;branch.body=std::move(branches[i].second);branch.other=std::move(otherwise);otherwise={std::move(branch)};}
            return std::move(otherwise[0]);
        }
        if(eat("for")){s.kind=StmtKind::For;s.name=take().text;require("=");s.rhs=expression();terminator();s.body=block({"end"});require("end");s.quiet=terminator();return s;}
        if(eat("while")){s.kind=StmtKind::While;s.rhs=expression();terminator();s.body=block({"end"});require("end");s.quiet=terminator();return s;}
        if(eat("function")){s.kind=StmtKind::Function;s.output=take().text;require("=");s.name=take().text;require("(");if(!at(")")){do{s.params.push_back(take().text);}while(eat(","));}require(")");terminator();s.body=block({"end"});require("end");s.quiet=terminator();return s;}
        if(eat("break")){s.kind=StmtKind::Break;s.quiet=terminator();return s;}
        if(eat("continue")){s.kind=StmtKind::Continue;s.quiet=terminator();return s;}
        if(eat("return")){s.kind=StmtKind::Return;s.quiet=terminator();return s;}
        s.lhs=expression();
        if(eat("=")){s.kind=StmtKind::Assign;s.rhs=expression();if(s.lhs->kind!=ExprKind::Name&&s.lhs->kind!=ExprKind::Call&&s.lhs->kind!=ExprKind::CellIndex)throw std::runtime_error("line "+std::to_string(s.line)+": invalid assignment target");}
        else s.kind=StmtKind::Expression;
        s.quiet=terminator();return s;
    }
public:
    explicit AstParser(const std::string&source):tokens(tokenize(source)){}
    std::vector<Stmt> parse(){auto result=block({});require("<eof>");return result;}
};
}

