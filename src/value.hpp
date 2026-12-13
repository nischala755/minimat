#pragma once
#include "array.hpp"
#include <memory>
#include <variant>
#include <string>
#include <sstream>

namespace minimat {
struct Cell;
struct Value {
    std::variant<Array,std::shared_ptr<Cell>> data;
    bool logical=false;
    Value():data(Array(0)){}
    Value(Array a):data(std::move(a)){}
    Value(Array a,bool isLogical):data(std::move(a)),logical(isLogical){}
    Value(double x):data(Array(x)){}
    Value(std::shared_ptr<Cell> c):data(std::move(c)){}
    bool numeric() const {return std::holds_alternative<Array>(data);}
    const Array& array() const {if(!numeric())throw std::runtime_error("numeric array required");return std::get<Array>(data);}
    Array& array(){if(!numeric())throw std::runtime_error("numeric array required");return std::get<Array>(data);}
    const Cell& cell() const;
    Cell& cell();
    bool truth() const {const auto&a=array();if(!a.scalar())throw std::runtime_error("condition must be scalar");return a.linear(0)!=0;}
};
struct Cell {
    std::vector<size_t> shape;
    std::vector<Value> values;
    Cell(std::vector<size_t> s,std::vector<Value> v):shape(std::move(s)),values(std::move(v)){}
};
inline const Cell& Value::cell() const {if(numeric())throw std::runtime_error("cell array required");return *std::get<std::shared_ptr<Cell>>(data);}
inline Cell& Value::cell(){if(numeric())throw std::runtime_error("cell array required");auto&ptr=std::get<std::shared_ptr<Cell>>(data);if(!ptr.unique())ptr=std::make_shared<Cell>(*ptr);return *ptr;}
inline size_t checked_index(double x,size_t limit){if(!std::isfinite(x)||x<1||std::floor(x)!=x||x>limit)throw std::runtime_error("index out of bounds");return (size_t)x-1;}
inline std::string display(const Value&v){
    if(!v.numeric()){const auto&c=v.cell();return "cell " + std::to_string(c.shape.at(0)) + "x" + std::to_string(c.shape.at(1));}
    const auto&a=v.array();std::string out;
    if(a.shape().size()>2){out="array [";for(size_t i=0;i<a.shape().size();++i){if(i)out+="x";out+=std::to_string(a.shape()[i]);}return out+"]";}
    for(size_t r=0;r<a.rows();++r){for(size_t c=0;c<a.cols();++c){if(c)out+=" ";std::ostringstream number;number.precision(12);number<<a.at(r,c);out+=number.str();}out+='\n';}
    return out;
}
}

