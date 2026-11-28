/*!
        @file    bridgeIO.h

        @brief   并行环境下可控制日志级别的输出

        @author  Satoru Ueda (maintained by I.Kanamori)
 */

#ifndef BRIDGEIO_INCLUDED
#define BRIDGEIO_INCLUDED

#include <iostream>
#include <fstream>
#include <string>
#include <stack>
#include <cstdarg>
#include "runtime/communicator.h"

//! BridgeIO：并行环境下可控制日志级别的输出。

/**
   BridgeIO 在并行环境下提供可控制日志级别的输出。
   日志级别由强到弱共 4 级：

    CRUCIAL,
    GENERAL,
    DETAILED,
    PARANOIAC

   支持多线程。  [3 Mar 2015 Y.Namekawa]

   * 可指定进程，只有指定的进程打开文件。
   * 移除了 ildg_os_
   * 缩进线程安全
       [22 April 2025 I.Kanamori]
*/

namespace Bridge {
enum VerboseLevel { CRUCIAL, GENERAL, DETAILED, PARANOIAC };

class BridgeIO {
  public:
    static const std::string class_name;

  public:
    // 构造函数
    BridgeIO(const std::string &filename = "stdout");
    BridgeIO(const std::string &filename, int node);
    BridgeIO(const std::string &filename, int node, std::ios_base::openmode mode);

    virtual ~BridgeIO();

    // 设置输出到文件或流
    void init(const std::string &filename);
    void init(const std::string &filename, int node);
    void init(const std::string &filename, int node, std::ios_base::openmode mode);

    void init(const std::ostream &os);           // 用于安全的 sprintf
    void init(const std::ostream &os, int node); // 用于安全的 sprintf

    // 弹出当前输出流
    void unset();

    // C 风格日志输出
    // 默认日志级别，进程 0
    void crucial(const char *format, ...);
    void general(const char *format, ...);
    void detailed(const char *format, ...);
    void paranoiac(const char *format, ...);

    // 指定日志级别，进程 0
    void crucial(VerboseLevel vl, const char *format, ...);
    void general(VerboseLevel vl, const char *format, ...);
    void detailed(VerboseLevel vl, const char *format, ...);
    void paranoiac(VerboseLevel vl, const char *format, ...);

    // 指定日志级别与进程
    void crucial(VerboseLevel vl, int node, const char *format, ...);
    void general(VerboseLevel vl, int node, const char *format, ...);
    void detailed(VerboseLevel vl, int node, const char *format, ...);
    void paranoiac(VerboseLevel vl, int node, const char *format, ...);

    void increase_indent();
    void decrease_indent();

    int indent_level() { return m_indent_level; }
    void set_indent(const int level);

    bool isOpen();

    std::ostream &getStream();

    // #ifdef ENABLE_ILDG_TAG
    DEPRECATED
    void ildg_init(const std::ostream &os) {}
    DEPRECATED
    void ildg_init(const std::string &filename) {}
    DEPRECATED
    void ildg(const char *format, ...) {}

    //    std::ostream& getILDGStream();
    // #endif

    // VerboseLevel 与字符串表示之间的转换
    static VerboseLevel set_verbose_level(const std::string &str);
    static std::string get_verbose_level(const VerboseLevel vl);

  private:
    // 禁用拷贝构造与赋值。
    BridgeIO(const BridgeIO &);
    BridgeIO &operator=(const BridgeIO &);

    // C 风格日志输出的主方法
    inline void print(VerboseLevel level, VerboseLevel write_level, int node, const char *format,
                      va_list &arg);

    // 内部方法
    void push_();
    void rewind_();
    void tidyup_();

  private:
    // 当前输出目标
    std::ostream *os_;

    // 先前的输出目标
    // std::stack<std::ostream *> stack_;

    // 工作缓冲区
    char buff_[1024];

    static int m_indent_level;

    // 当前输出信息
    int m_node_write;

    // 先前的信息
    struct os_info {
        std::ostream *os;
        int node_write;
    };

    std::stack<os_info> stack_;
};

extern BridgeIO vout;
} // namespace Bridge
#endif // BRIDGE_IO_INCLUDED
