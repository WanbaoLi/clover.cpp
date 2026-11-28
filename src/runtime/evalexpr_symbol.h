/*!
        @file    evalexpr_symbol.h

        @brief   表达式符号表的声明。

        @author  Tatsumi Aoyama  (aoym)

*/

#ifndef EVALEXPR_SYMBOL_INCLUDED
#define EVALEXPR_SYMBOL_INCLUDED

#include <map>
#include <string>
#include "io/bridgeIO.h"

typedef double (*function_t)(double);

class SymbolTable {
  private:
    enum ValueType {
        VARIABLE,
        FUNCTION,
    };

    struct SymbolRecord {
        ValueType type;
        union {
            double val;
            function_t fptr;
        } value;
    };

    typedef std::map<std::string, SymbolRecord> SymbolMap_t;

    SymbolMap_t table;

  public:
    bool find_symbol(const std::string &name);

    bool put_symbol(const std::string &name, const double value);
    bool put_symbol(const std::string &name, const function_t tptr);

    double get_symbol_value(const std::string &name) const;
    function_t get_symbol_function(const std::string &name) const;

    void print() const;
};
#endif
