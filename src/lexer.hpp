#pragma once
#include <cctype>
#include <stdexcept>
#include <string>
#include <vector>

namespace minimat {
struct Token {std::string text;size_t line;};
inline std::vector<Token> tokenize(const std::string&source){
    std::vector<Token> out;size_t line=1;
    for(size_t i=0;i<source.size();){
        char ch=source[i];
        if(ch=='\r'){++i;continue;}
        if(ch=='\n'){out.push_back({"\n",line++});++i;continue;}
        if(std::isspace((unsigned char)ch)){++i;continue;}
        if(ch=='%'){while(i<source.size()&&source[i]!='\n')++i;continue;}
        if(std::isdigit((unsigned char)ch)||(ch=='.'&&i+1<source.size()&&std::isdigit((unsigned char)source[i+1]))){
            size_t start=i;bool dot=false;
            while(i<source.size()&&(std::isdigit((unsigned char)source[i])||(!dot&&source[i]=='.'))){if(source[i]=='.')dot=true;++i;}
            if(i<source.size()&&(source[i]=='e'||source[i]=='E')){size_t e=i++;if(i<source.size()&&(source[i]=='+'||source[i]=='-'))++i;size_t digits=i;while(i<source.size()&&std::isdigit((unsigned char)source[i]))++i;if(i==digits)throw std::runtime_error("invalid exponent at line "+std::to_string(line));(void)e;}
            out.push_back({source.substr(start,i-start),line});continue;
        }
        if(std::isalpha((unsigned char)ch)||ch=='_'){size_t start=i++;while(i<source.size()&&(std::isalnum((unsigned char)source[i])||source[i]=='_'))++i;out.push_back({source.substr(start,i-start),line});continue;}
        if(i+1<source.size()){
            auto pair=source.substr(i,2);
            if(pair=="=="||pair=="~="||pair=="<="||pair==">="||pair=="&&"||pair=="||"||pair==".*"||pair=="./"||pair==".^"||pair==".'") {out.push_back({pair,line});i+=2;continue;}
        }
        if(std::string("+-*/\\^=<>~&|:;,()[]{}'").find(ch)==std::string::npos)throw std::runtime_error("unexpected character at line "+std::to_string(line));
        out.push_back({std::string(1,ch),line});++i;
    }
    out.push_back({"<eof>",line});return out;
}
}

