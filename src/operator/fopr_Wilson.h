/*!
        @file    fopr_Wilson.h

        @brief  Wilson 费米子算符类 Fopr_Wilson 的声明。

        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FOPR_WILSON_IMPL_IMP_INCLUDED
#define FOPR_WILSON_IMPL_IMP_INCLUDED

// #include "operator/fopr_Wilson.h"
#include "operator/fopr.h"

#include "field/shiftField_lex.h"
#include "math/gammaMatrixSet.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! Wilson 费米子算符。

/*!
    这个费米子算符定义标准的 Wilson 费米子。
    gamma 矩阵表示在构造时以控制字符串 "Dirac"（默认）或 "Chiral" 给出，
    用于构造 Fopr_Wilson 实例。
    `mode'（乘的是 D、Ddag、H、DdagD 中的哪一个）通过设置指向这些函数的
    指针 m_mult 与 m_mult_dag 来控制。
    初始时它们指向 mult_undef()，表示模式尚未设置。
    必须在调用 mult() 之前调用 set_mode(string)。
                                    [24 Dec 2011 H.Matsufuru]
 */

namespace Imp {
class Fopr_Wilson : public Fopr {
  public:
    static const std::string class_name;

  private:
    // 输入参数
    double m_kappa;              //!< 跃迁参数
    std::vector<int> m_boundary; //!< 边界条件
    std::string m_repr;          //!< gamma 矩阵表示
    Bridge::VerboseLevel m_vl;   //!< 输出详细级别

    std::string m_mode; //!< mult 模式

    // 内部数据成员
    int m_Nc, m_Nd, m_Nvc, m_Ndf;
    int m_Nx, m_Ny, m_Nz, m_Nt;
    int m_Nvol, m_Ndim;

    const Field_G *m_U; //!< 规范场配置。

    std::vector<double> m_boundary_each_node; //!< 各节点上的边界条件。

    //! 通信缓冲区数组。
    double *vcp1_xp, *vcp2_xp, *vcp1_xm, *vcp2_xm;
    double *vcp1_yp, *vcp2_yp, *vcp1_ym, *vcp2_ym;
    double *vcp1_zp, *vcp2_zp, *vcp1_zm, *vcp2_zm;
    double *vcp1_tp, *vcp2_tp, *vcp1_tm, *vcp2_tm;

    Field m_w1, m_w2; //!< 工作场

  public:
    //! 标准构造函数。
    Fopr_Wilson(const Parameters &params) { init(params); }

    DEPRECATED
    Fopr_Wilson() { init("Dirac"); }

    DEPRECATED
    Fopr_Wilson(const std::string repr) { init(repr); }

    ~Fopr_Wilson() { tidyup(); }

    void set_parameters(const Parameters &params);

    void set_parameters(const double kappa, const std::vector<int> bc);

    void get_parameters(Parameters &params) const;

    void set_config(Field *U);

    void set_mode(const std::string mode);

    std::string get_mode() const { return m_mode; }

    void mult(Field &v, const Field &w);

    void mult_dag(Field &v, const Field &w);

    void mult(Field &v, const Field &w, const std::string mod);

    void mult_dag(Field &v, const Field &w, const std::string mode);

    void mult_gm5(Field &v, const Field &w);

    void D(Field &v, const Field &w);

    void Ddag(Field &v, const Field &w);

    void DdagD(Field &v, const Field &w);

    void DDdag(Field &v, const Field &w);

    void H(Field &v, const Field &w);

    void D_ex(Field &v, const int ex1, const Field &f, const int ex2);

    void mult_gm5p(const int mu, Field &, const Field &);

    void proj_chiral(Field &w, const int ex1, const Field &v, const int ex2, const int ipm);

    void mult_up(const int mu, Field &, const Field &);
    void mult_dn(const int mu, Field &, const Field &);

    int field_nvol() { return m_Nvol; }
    int field_nin() { return m_Nvc * m_Nd; }
    int field_nex() { return 1; }

    double flop_count();

  private:
    // 禁止拷贝
    Fopr_Wilson(const Fopr_Wilson &) {}
    Fopr_Wilson &operator=(const Fopr_Wilson &);

    //! 待废弃。
    void init(const std::string repr);

    //! 待废弃。
    void init();

    //! 标准初始化设置。
    void init(const Parameters &params);

    //! 初始化的主要部分。
    void setup();

    //! 收尾清理。
    void tidyup();

    void mult_gm5_chiral(Field &, const Field &);
    void mult_gm5_dirac(Field &, const Field &);

    void D_ex_chiral(Field &, const int ex1, const Field &, const int ex2);
    void D_ex_dirac(Field &, const int ex1, const Field &, const int ex2);

    void D_ex_chiral_alt(Field &, const int ex1, const Field &, const int ex2);
    void D_ex_dirac_alt(Field &, const int ex1, const Field &, const int ex2);

    void mult_xp(Field &, const Field &);
    void mult_xm(Field &, const Field &);
    void mult_yp(Field &, const Field &);
    void mult_ym(Field &, const Field &);
    void mult_zp(Field &, const Field &);
    void mult_zm(Field &, const Field &);

    void mult_tp_dirac(Field &, const Field &);
    void mult_tm_dirac(Field &, const Field &);
    void mult_tp_chiral(Field &, const Field &);
    void mult_tm_chiral(Field &, const Field &);

    void daypx(Field &, const double, const Field &);
    void clear(Field &);

#ifdef USE_FACTORY
  private:
    static Fopr *create_object() { return new Fopr_Wilson(); }

    static Fopr *create_object_with_repr(const std::string &repr) { return new Fopr_Wilson(repr); }

    static Fopr *create_object_with_params(const Parameters &params) {
        return new Fopr_Wilson(params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Fopr::Factory_noarg::Register("Wilson/Imp", create_object);
        init &= Fopr::Factory_string::Register("Wilson/Imp", create_object_with_repr);
        init &= Fopr::Factory_params::Register("Wilson/Imp", create_object_with_params);
        return init;
    }
#endif
};
} // namespace Imp 结束

using Fopr_Wilson = Imp::Fopr_Wilson;

#endif /* FOPR_WILSON_IMPL_IMP_INCLUDED */
