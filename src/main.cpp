#include "interpreter.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

int main(int argc,char**argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"MiniMAT C++17 interpreter\nusage: minimat [script.m]\nWith no script, input is read from stdin.\n";return 0;}
    if(argc==2&&std::string(argv[1])=="--version"){std::cout<<"MiniMAT 0.2.0\n";return 0;}
    if(argc>2){std::cerr<<"usage: minimat [script.m]\n";return 2;}
    std::ifstream file;
    if(argc==2){file.open(argv[1]);if(!file){std::cerr<<"cannot open script: "<<argv[1]<<'\n';return 2;}}
    std::istream&input=argc==2?static_cast<std::istream&>(file):std::cin;
    std::ostringstream text;text<<input.rdbuf();
    try{auto program=minimat::AstParser(text.str()).parse();minimat::Interpreter interpreter(std::cout);interpreter.run(program);}
    catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}

