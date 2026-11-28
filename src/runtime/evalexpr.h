/*!
        @file    evalexpr.h

        @brief   数学表达式求值器的声明。

        @author  Tatsumi Aoyama (aoym)

*/

#ifndef EVALEXPR_INCLUDED
#define EVALEXPR_INCLUDED

#include <map>
#include <string>
#include <cstring>

#include "runtime/evalexpr_parser.h"
#include "runtime/evalexpr_symbol.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 用于参数串中代数表达式的 EvalExpr 类

/**
   EvalExpr 类提供对参数串中代数表达式求值的支持。
   表达式求值为单个双精度值。

   支持的表达式包括中缀记法的算术运算、
   若干超越函数（包括三角函数和对数函数），
   以及 pi 等数值常量。
 */

class EvalExpr {
  public:
    typedef yy::parser::semantic_type semantic_type;
    typedef yy::parser::token token;

    EvalExpr(const std::string &line, bool debug = false)
        : m_src(line), m_pos(0), m_result(0), m_trace(debug) {}

    // 词法分析器
    int next_token(semantic_type &yylval);

    // 解析
    //  bool parse(double& result);
    double parse();

    // 符号表操作
    double get_symbol_value(char const *name);
    function_t get_symbol_function(char const *name);

    // 解析器接口
    void set_result(double result);

    void error(const std::string &msg);

  private:
    const std::string m_src;
    unsigned int m_pos;
    double m_result;

    bool m_trace;

    static SymbolTable global_symbol_table;
};

// 供解析器使用的词法分析器接口
int yylex(EvalExpr::semantic_type *yylval, EvalExpr &driver);

#endif
