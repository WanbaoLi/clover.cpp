/*!
        @file    parameters.h

        @brief   参数类与结构化参数集的基础定义。

        @author  Hideo Matsufuru (matsufuru)

 */

#ifndef PARAMETERS_INCLUDED
#define PARAMETERS_INCLUDED

#include <string>
#include <map>
#include <vector>
#include <sstream>

#include "runtime/communicator.h"
#include "runtime/parameterCheck.h"

#include "io/bridgeIO.h"
using Bridge::vout;

using std::map;
using std::string;
using std::vector;

//! 参数类

/*!
    Parameters 的基类。
    本类为结构化参数集提供通用基础。
                                       [17 Jul 2012 H.Matsufuru]
    fetch 已改为返回 int，而非青木（Aoyama）先生原始代码中的 bool。
                                       [16 Jun 2013 Y.Namekawa]

    重构为参数容器。
                                       [25 June 2016 T.Aoyama]
    增加 set_bool。                    [26 Dec 2018 Y.Namekawa]
 */

class Parameters {
  public:
    static const std::string class_name;

  public:
    Parameters();
    virtual ~Parameters() {}

    void set_bool(const string &key, const bool value);
    void set_double(const string &key, const double value);
    void set_int(const string &key, const int value);
    void set_string(const string &key, const string &value);
    void set_double_vector(const string &key, const vector<double> &value);
    void set_int_vector(const string &key, const vector<int> &value);
    void set_string_vector(const string &key, const vector<string> &value);
    void set_Parameters(const string &key, const Parameters &value);
    void set_VerboseLevel(const Bridge::VerboseLevel value);

    double get_double(const string &key) const;
    int get_int(const string &key) const;
    unsigned long get_unsigned_long(const string &key) const;
    string get_string(const string &key) const;
    bool get_bool(const string &key) const;

    vector<double> get_double_vector(const string &key) const;
    vector<int> get_int_vector(const string &key) const;
    vector<string> get_string_vector(const string &key) const;

    Parameters get_Parameters(const string &key) const;
    Parameters &get_Parameters(const string &key);
    Bridge::VerboseLevel get_VerboseLevel() const;

    Parameters lookup(const string &key) const { return get_Parameters(key); }
    Parameters &lookup(const string &key) { return get_Parameters(key); }

    int fetch_double(const string &key, double &value) const;
    int fetch_int(const string &key, int &value) const;
    int fetch_unsigned_long(const string &key, unsigned long &value) const;
    int fetch_string(const string &key, string &value) const;
    int fetch_bool(const string &key, bool &value) const;
    int fetch_double_vector(const string &key, vector<double> &value) const;
    int fetch_int_vector(const string &key, vector<int> &value) const;
    int fetch_string_vector(const string &key, vector<string> &value) const;
    int fetch_VerboseLevel(Bridge::VerboseLevel &value) const;

    bool find_double(const string &key) const;
    bool find_int(const string &key) const;
    bool find_unsigned_long(const string &key) const;
    bool find_string(const string &key) const;
    bool find_bool(const string &key) const;
    bool find_double_vector(const string &key) const;
    bool find_int_vector(const string &key) const;
    bool find_string_vector(const string &key) const;
    bool find_Parameters(const string &key) const;

    bool is_set(const string &key) const;

    // 打印内容。
    void print(const string &indent = "") const;

    // 已废弃，仅用于保持兼容性。
    void Register_double(const string &key, const double defvalue);
    void Register_int(const string &key, const int defvalue);
    void Register_string(const string &key, const string &defvalue);
    void Register_double_vector(const string &key, const vector<double> &defvalue);
    void Register_int_vector(const string &key, const vector<int> &defvalue);
    void Register_string_vector(const string &key, const vector<string> &defvalue);
    void Register_Parameters(const string &key, const Parameters &defvalue);
    void Register_Parameters(const string &key, Parameters *const defvalue);

  private:
    // 标量
    map<string, double> m_map_double;
    map<string, int> m_map_int;
    map<string, string> m_map_string;
    // 数组
    map<string, vector<double>> m_map_double_vector;
    map<string, vector<int>> m_map_int_vector;
    map<string, vector<string>> m_map_string_vector;
    // 映射
    map<string, Parameters> m_map_parameters;
    // 详细级别
    Bridge::VerboseLevel m_vlevel;

    // 工具函数
    double convert_to_double(const string &) const;
    vector<double> convert_to_double(const vector<string> &) const;

    int convert_to_int(const string &) const;
    vector<int> convert_to_int(const vector<string> &) const;

    bool convert_to_bool(const string &) const;
    bool convert_to_bool(int) const;

  public:
    // 用于调试
    void dump(const string &indent = "") const;

    // 工具函数
    template <typename T> static string to_string(const vector<T> &v) {
        std::stringstream ss;

        ss << "[";
        for (size_t i = 0, n = v.size(); i < n; ++i) {
            if (i > 0)
                ss << ", ";
            ss << v[i];
        }
        ss << "]";

        return ss.str();
    }
};
#endif
