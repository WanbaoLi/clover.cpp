/*!
    @file    field.h

    @brief   Field 类：场型容器的声明。

    @author  Hideo Matsufuru (matufuru)
*/

#ifndef FIELD_INCLUDED
#define FIELD_INCLUDED

#include <iostream>
#include <valarray>
#include <string>
#include <assert.h>

#include "runtime/commonParameters.h"
#include "runtime/communicator.h"

#include <complex>
#include "bridge_defs.h"

//! Field 类型对象的容器。

/*!
    该类定义具有三个尺寸参数的场型量：Nin 为格点上自由度、
    Nvol 为格点自由度、Nex 为额外自由度。
    这些自由度的具体结构不在本类中定义，而在子类中定义。
    表达式模板由 J.Noaki 实现。
    [28 Dec 2011 H.Matsufuru]
    新增 dot_and_norm2、dotc_and_norm2
                                    [30 Sep 2019 I.Kanamori]
    myindex 的类型由 int 改为 size_t
                                    [ 6 Jan 2020 I.Kanamori]
    修复 dot(const Field& y, const int exy, ...)，由 Hiroki Ohata 报告。
                                    [ 7 May 2021 Y.Namekawa]
*/
class Field {
public:
    //  enum element_type { REAL = 1, COMPLEX = 2 };
    typedef Element_type::type element_type;
    typedef double real_t; // [23 Apr 2018 H.M. 添加]
    static const std::string class_name;

protected:
    int m_Nin;                   //!< 内部自由度
    int m_Nvol;                  //!< 格点体积
    int m_Nex;                   //!< 外部自由度
    element_type m_element_type; //!< 场的复数类型

    std::valarray<double> field;

    // valarray 接受 size_t，因此这里不使用 long_t
    inline size_t myindex(const int jin, const int site, const int jex) const {
        return jin + m_Nin * ((size_t)site + m_Nvol * jex);
    }

    Bridge::VerboseLevel m_vl;

public:
    Field()
        : m_Nin(0), m_Nvol(0), m_Nex(0), m_element_type(Element_type::COMPLEX), field(0),
          m_vl(CommonParameters::Vlevel()) {
        check();
    }

    Field(const int Nin, const int Nvol, const int Nex,
          const element_type cmpl = Element_type::COMPLEX)
        : m_Nin(Nin), m_Nvol(Nvol), m_Nex(Nex), m_element_type(cmpl), field(ntot()),
          m_vl(CommonParameters::Vlevel()) {
        check();
    }

    Field clone() const { return Field(m_Nin, m_Nvol, m_Nex, m_element_type); }

    void reset(const int Nin, const int Nvol, const int Nex,
               const element_type cmpl = Element_type::COMPLEX) {
        if ((m_Nin == Nin) && (m_Nvol == Nvol) && (m_Nex == Nex) && (m_element_type == cmpl))
            return;

        m_Nin = Nin;
        m_Nvol = Nvol;
        m_Nex = Nex;
        m_element_type = cmpl;

        field.resize(ntot());
    }

    // 赋值
    Field &operator=(const Field &v) {
        assert(check_size(v.nin(), v.nvol(), v.nex()));
        copy(*this, v);
        return *this;
    }

private:
    void check();

public:
    int nin() const { return m_Nin; }
    int nvol() const { return m_Nvol; }
    int nex() const { return m_Nex; }
    element_type field_element_type() const { return m_element_type; }

    int ntot() const { return m_Nin * m_Nvol * m_Nex; }
    int size() const { return ntot(); }

    //! 检查尺寸参数。[23 May 2016 H.Matsufuru]
    bool check_size(const int nin, const int nvol, const int nex) const {
        bool chk = true;

        if ((m_Nin != nin) || (m_Nvol != nvol) || (m_Nex != nex))
            chk = false;
        return chk;
    }

    double cmp(const int jin, const int site, const int jex) const {
        return field[myindex(jin, site, jex)];
    }

    double cmp(const int i) const { return field[i]; }

    const double *ptr(const int jin, const int site, const int jex) const {
        // 使用 C++03 时需要 const_cast。
        return &(const_cast<std::valarray<double> &>(field)[myindex(jin, site, jex)]);
    }

    double *ptr(const int jin, const int site, const int jex) {
        return &field[myindex(jin, site, jex)];
    }

    const double *ptr(const int i) const {
        // 使用 C++03 时需要 const_cast。
        return &(const_cast<std::valarray<double> &>(field)[i]);
    }

    double *ptr(const int i) { return &field[i]; }

    void set(const int jin, const int site, const int jex, double v) {
        field[myindex(jin, site, jex)] = v;
    }

    void set(const int i, double v) { field[i] = v; }

    void set(double a);

    void setc(double a);

    void setc(std::complex<double> a);

    void add(const int jin, const int site, const int jex, double v) {
        field[myindex(jin, site, jex)] += v;
    }

    void add(const int i, double v) { field[i] += v; }

    void setpart_ex(int ex, const Field &w, int exw) {
        assert(ex < nex());
        assert(exw < w.nex());
        return copy(*this, ex, w, exw);
    }

    void addpart_ex(int ex, const Field &w, int exw) {
        assert(ex < nex());
        assert(exw < w.nex());
        return axpy(*this, ex, 1.0, w, exw);
    }

    void addpart_ex(int ex, const Field &w, int exw, double prf) {
        assert(ex < nex());
        assert(exw < w.nex());
        return axpy(*this, ex, prf, w, exw);
    }

    // BLAS 风格例程（友元声明）

    double norm2() const;

    double norm() const { return sqrt(norm2()); }

    void xI();

    friend double dot(const Field &y, const Field &x);

    friend double dot(const Field &y, const int exy, const Field &x, const int exx);

    //! 同时计算 <y|x>、<y|y> 和 <x|x>
    friend void dot_and_norm2(double &yx, double &y2, double &x2, const Field &y, const Field &x);

    friend void dot_and_norm2(double &yx, double &y2, double &x2, const Field &y, const int exy,
                              const Field &x, const int exx);

    friend std::complex<double> dotc(const Field &y, const Field &x);

    friend std::complex<double> dotc(const Field &y, const int exy, const Field &x, const int exx);

    //! 同时计算 <y|x>、<y|y> 和 <x|x>
    friend void dotc_and_norm2(double &yx, double &y2, double &x2, const Field &y, const Field &x);

    friend void dotc_and_norm2(double &yx, double &y2, double &x2, const Field &y, const int exy,
                               const Field &x, const int exx);

    friend void axpy(Field &y, const double a, const Field &x);

    friend void axpy(Field &y, const int exy, const double a, const Field &x, const int exx);

    friend void axpy(Field &y, const std::complex<double> a, const Field &x);

    friend void axpy(Field &y, const int exy, const std::complex<double> a, const Field &x, const int exx);

    friend void scal(Field &x, const double a);

    friend void scal(Field &x, const int exx, const double a);

    friend void scal(Field &x, const std::complex<double> a);

    friend void scal(Field &x, const int exx, const std::complex<double> a);

    friend void copy(Field &y, const Field &x);

    friend void copy(Field &y, const int exy, const Field &x, const int exx);

    friend void aypx(const double a, Field &y, const Field &x);

    friend void aypx(const std::complex<double> a, Field &y, const Field &x);

    //! \brief 计算场的统计量。
    //! 在全局格点上求平均值、最大值和偏差。
    //! 格点上自由度按平方和求和，不做平均。
    //!
    void stat(double &Fave, double &Fmax, double &Fdev) const;
};

// 定义在 Field 类之外的 BLAS 风格例程。

//! dot(y,x) := y^T x
//! 注意：按实向量处理。
double dot(const Field &y, const Field &x);

//! dot(y[j], x[k]) := y[j]^T x[k]
double dot(const Field &y, const int exy, const Field &x, const int exx);

//! dotc(y, x) := y^dag x
//! x、y 可为实向量或复向量（元素类型必须相同）。
std::complex<double> dotc(const Field &y, const Field &x);

//! dotc(y, j, x, k) := y[j]^dag x[k]
std::complex<double> dotc(const Field &y, const int exy, const Field &x, const int nexx);

//! axpy(y, a, x):  y := a * x + y
void axpy(Field &y, const double a, const Field &x);

//! axpy(y, j, a, x, k):  y[j] := a * x[k] + y[j]
void axpy(Field &y, const int exy, const double a, const Field &x, const int exx);

//! axpy(y, a, x):  y := a * x + y
//! 若 x 或 y 为实向量则失败
void axpy(Field &y, const std::complex<double> a, const Field &x);

//! axpy(y, j, a, x, k):  y[j] := a * x[k] + y[j]
void axpy(Field &y, const int exy, const std::complex<double> a, const Field &x, const int exx);

//! scal(x, a): x = a * x
void scal(Field &x, const double a);

//! scal(x, k, a): x[k] = a * x[k]
void scal(Field &x, const int exx, const double a);

//! scal(x, a): x = a * x
//! 若 x 为实向量则失败
void scal(Field &x, const std::complex<double> a);

//! scal(x, k, a): x[k] = a * x[k]
void scal(Field &x, const int exx, const std::complex<double> a);

//! copy(y, x): y = x
void copy(Field &y, const Field &x);

//! copy(y, j, x, k): y[j] = x[k]
void copy(Field &y, const int exy, const Field &x, const int exx);

//! aypx(y, a, x):  y := a * y + x
void aypx(const double a, Field &y, const Field &x);

//! aypx(y, a, x):  y := a * y + x
//! 若 x 或 y 为实向量则失败
void aypx(const std::complex<double> a, Field &y, const Field &x);

#endif
