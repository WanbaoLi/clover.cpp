/*!
    @file    afopr_Clover_dd.h
    @brief  域分解 Clover 费米子算符类的声明。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_AFOPR_CLOVER_DD_INCLUDED
#define QXS_AFOPR_CLOVER_DD_INCLUDED

#include <cstdio>
#include <cstdlib>

#include <string>
using std::string;

#include <vector>
using std::vector;

#include "operator/afopr_dd.h"
#include "kernels/sap_eo_avx512.hpp"

#include "runtime/commonParameters.h"
#include "runtime/parameters.h"
#include "io/bridgeIO.h"
using Bridge::vout;

#include "runtime/communicator.h"
#include "runtime/communicator_mpi.h"

#include "operator/fopr_CloverTerm.h"

#include "field/afield.h"
#include "field/aindex_lex.h"

class Field;

/*!
    QXS 分支中域分解 Clover 费米子算符的实现（词典序索引）。
                                        [25 Dec 2022 H.Matsufuru]
*/
template <typename AFIELD> class AFopr_Clover_dd : public AFopr_dd<AFIELD> {
public:
    typedef typename AFIELD::real_t real_t;
    static const std::string class_name;

protected:
    int m_Nc, m_Nd, m_Nvc, m_Ndf, m_Ndim;
    int m_Nx, m_Ny, m_Nz, m_Nt, m_Nst;
    int m_Nxv, m_Nyv, m_Nstv;

    real_t m_CKs;                //!< 跃迁参数
    real_t m_csw;                //!< Clover 系数
    std::vector<int> m_boundary; //!< 边界条件指针
    std::string m_repr;          //!< gamma 矩阵表示

    Bridge::VerboseLevel m_vl; //!< 输出详细级别

    std::vector<int> m_block_size; //!< 块大小

    int m_Ieo; //!< 以块为单位的原点的奇偶标记

    Field *m_conf;   //!< 原始规范场配置
    AFIELD m_U;      //!< 带边界条件的规范场配置副本
    AFIELD m_Ublock; //!< 带块条件的规范场配置副本

    std::string m_mode; //!< mult 模式

    Fopr_CloverTerm *m_fopr_csw; //!< clover 项（核心库）

    AFIELD m_v2;

    AFIELD m_T;
    AFIELD m_Tinv; //!< clover 项

    Field_F m_w1, m_w2;

    int m_Nsize[4];       //!< 格点尺寸（x 方向上为 Nxv）
    int m_block_sizev[4]; //!< 以 SIMD 向量为单位的块大小

    int do_comm[4];  // 通信开关（4=Ndim）：(0: n, 1: y)。
    int do_comm_any; // 通信开关（若需要通信）：(0: n, 1: y)。

    std::vector<int> m_bdsize;
    using allocator_t = typename AFIELD::template aligned_allocator<char>;
    using Channel = Channel_impl<allocator_t>;
    std::vector<Channel> chsend_up, chrecv_up, chsend_dn, chrecv_dn;
    ChannelSet chset_send, chset_recv;

public:
    //! 构造函数。
    AFopr_Clover_dd(const Parameters &params) : AFopr_dd<AFIELD>() { init(params); }

    //! 析构函数。
    ~AFopr_Clover_dd() { tidyup(); }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 直接以数值设置参数。
    void set_parameters(real_t CKs, real_t csw, std::vector<int> bc, std::vector<int> block_size);

    //! 通过 Parameter 对象获取参数
    void get_parameters(Parameters &params) const;

    //! 设置规范场配置（通用接口）。
    void set_config(Field *u);

    //! QXS 版本需要转换旋量场。
    bool needs_convert() { return true; }

    //! 旋量场的转换。
    void convert(AFIELD &v, const Field &w);

    //! 旋量场的逆向转换。
    void reverse(Field &v, const AFIELD &w);

    //! 返回规范场配置的指针。
    inline Field *get_conf(void) { return m_conf; }

    //! 设置 mult 模式。
    // void set_mode(std::string mode){ m_mode = mode; }
    void set_mode(std::string mode);

    //! 返回 mult 模式。
    std::string get_mode() const;

    void mult(AFIELD &, const AFIELD &);
    void mult_dag(AFIELD &, const AFIELD &);
    void mult_gm5(AFIELD &, const AFIELD &);

    void project_chiral(AFIELD &, const AFIELD &, int ch);

    void mult_up(int mu, AFIELD &, const AFIELD &);
    void mult_dn(int mu, AFIELD &, const AFIELD &);

    void mult_sap(AFIELD &, const AFIELD &, const int ieo);
    void mult_eo_blocks(AFIELD &v, const AFIELD &w, const int eo_out) override;
    bool solve_sap_minres(AFIELD &x, const AFIELD &b, AFIELD &r, AFIELD &p, const int ieo,
                          const int niter);
    void mult_dd(AFIELD &, const AFIELD &);
    void mult_dup(AFIELD &, const AFIELD &, const int mu);
    void mult_ddn(AFIELD &, const AFIELD &, const int mu);

    // 待废弃
    void mult_block_hop(AFIELD &v, const AFIELD &w, const int mu) { mult_dup(v, w, mu); }

    //! 返回内部自由度大小参数。
    int field_nin() { return 2 * m_Nc * m_Nd; }

    //! 返回局域体积大小参数。
    int field_nvol() { return m_Nst; }

    //! 返回外部自由度大小参数。
    int field_nex() { return 1; }

    //! 返回浮点运算次数。
    double flop_count() { return flop_count(m_mode); }

    //! 返回 mult_sap 的浮点运算次数。
    double flop_count_sap();

    //! 返回指定模式下的浮点运算次数。
    double flop_count(const std::string mode);

private:
    //! 初始化设置。
    void init(const Parameters &params);

    //! 收尾清理。
    void tidyup();

    //! 建立通信用通道。
    void setup_channels();

    //! 设置规范场配置（在 OpenMP 并行区内）。
    void set_config_omp(Field *u);

    //! 设置规范场配置（具体实现）。
    void set_config_impl(Field *u);

    //! 对链接变量施加块条件。
    void set_block_config(AFIELD &);

    //! set_csw 现在假定为 Dirac 表示。
    void set_csw();

    //! 旋转到手征表示的 set_csw。
    void set_csw_chrot();

    //! set_csw 现在假定为 Dirac 表示。
    void mult_csw(real_t *, real_t *);

    void DdagD(AFIELD &, const AFIELD &);
    void Ddag(AFIELD &, const AFIELD &);
    void H(AFIELD &, const AFIELD &);
    void D(AFIELD &, const AFIELD &);

    void mult_gm4(AFIELD &, const AFIELD &);

    //! 标准的 D mult。
    void mult_D(AFIELD &, const AFIELD &);

    //! 使用 mult_xp 等的 D mult。
    void mult_D_alt(AFIELD &, const AFIELD &);

    void mult_xp(real_t *, real_t *, int);
    void mult_xm(real_t *, real_t *, int);
    void mult_yp(real_t *, real_t *, int);
    void mult_ym(real_t *, real_t *, int);
    void mult_zp(real_t *, real_t *, int);
    void mult_zm(real_t *, real_t *, int);
    void mult_tp(real_t *, real_t *, int);
    void mult_tm(real_t *, real_t *, int);

    void mult_gm5(real_t *, real_t *);

    void clear(real_t *);

    void scal_local(real_t *, real_t);
    void aypx(real_t, real_t *, real_t *);
#ifdef __AVX512F__
    unique_ptr<SapEOAVX512::BlockPack> m_sap_pack;
    void build_sap_eo_avx512(AField<float, QXS> &ub, AField<float, QXS> &t, AField<float, QXS> &tinv) {
        if (m_block_size[0] != 4 || m_block_size[1] != 4 || m_block_size[2] != 4 || m_block_size[3] != 4)
            return;
#pragma omp master
        {
            if (!m_sap_pack)
                m_sap_pack.reset(new SapEOAVX512::BlockPack());
        }
#pragma omp barrier
        m_sap_pack->build(ub.ptr(0), t.ptr(0), tinv.ptr(0), m_Nsize, &m_block_size[0], VLENXS, VLENYS);
    }
    template <typename OTHER_FIELD>
    void build_sap_eo_avx512(OTHER_FIELD &, OTHER_FIELD &, OTHER_FIELD &) {}
    bool run_sap_eo_avx512(AField<float, QXS> &x, const AField<float, QXS> &b, int jeo, int niter) {
        if (!m_sap_pack || !m_sap_pack->valid || jeo < 0)
            return false;
        SapEOAVX512::solve_eo_blocks(x.ptr(0), const_cast<AField<float, QXS> &>(b).ptr(0),
                                     *m_sap_pack, m_CKs, niter, jeo);
        return true;
    }
    template <typename OTHER_FIELD>
    bool run_sap_eo_avx512(OTHER_FIELD &, const OTHER_FIELD &, int, int) { return false; }
#else
    template <typename OTHER_FIELD>
    void build_sap_eo_avx512(OTHER_FIELD &, OTHER_FIELD &, OTHER_FIELD &) {}
    template <typename OTHER_FIELD>
    bool run_sap_eo_avx512(OTHER_FIELD &, const OTHER_FIELD &, int, int) { return false; }
#endif
    void gm5_aypx(real_t, real_t *, real_t *);

#ifdef USE_FACTORY
private:
    static AFopr<AFIELD> *create_object_with_params(const Parameters &params) {
        return new AFopr_Clover_dd(params);
    }

public:
    static bool register_factory() {
        bool init1 =
            AFopr<AFIELD>::Factory_params::Register("Clover_dd", create_object_with_params);
        return init1;
    }
#endif
};

#endif
