/*!
        @file    fopr_Clover_eo.h

        @brief  奇偶预条件 Clover 费米子算符类 Fopr_Clover_eo 的声明。

        @author  Satoru Ueda (maintailed by H. Matsufuru)
*/

#ifndef FOPR_CLOVER_EO_INCLUDED
#define FOPR_CLOVER_EO_INCLUDED

#include "operator/fopr_Wilson_eo.h"
#include "operator/fopr_CloverTerm_eo.h"
#include "field/field_F.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 奇偶 Clover 费米子算符。

/*!
    本类是 Clover 费米子算符的奇偶版本。
    目前实现还比较粗糙，但可以正确工作，后续会补齐完整功能。
    目前只实现了奇偶预条件求解器所需的功能。
                                        [20 June 2012 S.UEDA]
    （编码历史可从 trac 恢复。）
    修改代码使其可用。                  [03 Mar 2013 Y.Namekawa]
    多线程化。                          [12 Jul 2014 H.Matsufuru]
    引入 unique_ptr 以避免内存泄漏
                                        [21 Mar 2015 Y.Namekawa]
    为 ver.2.0 做了修改。
                                        [04 Dec 2021 H.Matsufuru]
 */

class Fopr_Clover_eo : public Fopr_eo {
  public:
    static const std::string class_name;

  private:
    // 输入参数
    double m_kappa;              //!< 跃迁参数
    double m_cSW;                //!< clover 系数
    std::vector<int> m_boundary; //!< 边界条件
    std::string m_repr;          //!< gamma 矩阵类型
    Bridge::VerboseLevel m_vl;   //!< 输出详细级别

    std::string m_mode;

    // 内部数据成员
    int m_Nc, m_Nd, m_NinF, m_Ndim;
    int m_Nvol, m_Nvol2;

    Fopr_Wilson_eo *m_fopr_w;
    Fopr_CloverTerm_eo *m_fopr_csw;

    Index_eo m_idx;
    Field_G *m_U;

    Field m_w1, m_w2; //!< 工作场
    Field m_v1;       //!< 工作场

    bool m_compact_inverse = false;
    bool m_is_initial_step; //!< 避免重复设置

  public:
    DEPRECATED
    Fopr_Clover_eo(const std::string repr) { init(repr); }

    Fopr_Clover_eo(const Parameters &params) { init(params); }

    ~Fopr_Clover_eo() { tidyup(); }

    void set_parameters(const Parameters &params);

    void set_parameters(const double kappa, const double cSW, const std::vector<int> bc);

    void get_parameters(Parameters &params) const;

    void set_config(Field *U);

    void set_mode(const std::string mode);

    std::string get_mode() const { return m_mode; }

    void mult(Field &v, const Field &f);

    void mult_dag(Field &v, const Field &f);

    //奇偶费米子算符相关方法
    void preProp(Field &Be, Field &bo, const Field &b);

    //! 从完整的词典序解场中取出偶格点的 Schur 未知量。
    void extract_even(Field &xe, const Field &x) { m_idx.convertField(xe, x, 0); }

    void postProp(Field &x, const Field &xe, const Field &bo);

    //  const Field_F mult_csw_inv(const Field_F&, const int ieo);

    void mult_gm5(Field &, const Field &);

    void D(Field &v, const Field &f);
    void Ddag(Field &v, const Field &f);
    void DdagD(Field &v, const Field &f);
    void DDdag(Field &v, const Field &f);
    void H(Field &v, const Field &f);

    // Meo：ieo = 0：even <- odd，ieo = 1：odd <- even
    void Meo(Field &, const Field &, const int ieo);
    void Mdageo(Field &, const Field &, const int ieo);

    void mult_isigma(Field_F &w, const Field_F &f, const int mu, const int nu);

    int field_nin() { return 2 * m_Nc * m_Nd; }
    int field_nvol() { return m_Nvol2; }
    int field_nex() { return 1; }

    //! 返回浮点运算次数。
    double flop_count();

  private:
    void init(const std::string repr);

    void init(const Parameters &params);

    void setup();
    void allocate_work_fields();

    void tidyup();

#ifdef USE_FACTORY
  private:
    static Fopr *create_object_with_repr(const std::string &repr) {
        return new Fopr_Clover_eo(repr);
    }

    static Fopr *create_object_with_params(const Parameters &params) {
        return new Fopr_Clover_eo(params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Fopr::Factory_string::Register("Clover_eo", create_object_with_repr);
        init &= Fopr::Factory_params::Register("Clover_eo", create_object_with_params);
        return init;
    }
#endif
};
#endif
