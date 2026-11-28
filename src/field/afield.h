/*!
      @file    afield.h
      @brief   AField 模板类：带偏移的数组容器及其基本运算。
      @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_AFIELD_INCLUDED
#define QXS_AFIELD_INCLUDED

#include <cstddef>
#include <cstdio>
#include <vector>
#include <string>

#include "field/afield_base.h" // 主模板

#include "bridge_defs.h"
#include "bridge_complex.h"
#include "complexTraits.h"

#include "runtime/commonParameters.h"
#include "runtime/communicator.h"
#include "field/field.h"
#include "io/bridgeIO.h"
using Bridge::vout;

#include "field/alignment_size_qxs.h"
#include "kernels/define_params.h"
#include "aligned_allocator_impl.h"

template <typename REALTYPE> class AField<REALTYPE, QXS> {
  public:
    typedef REALTYPE real_t;
    typedef typename ComplexTraits<REALTYPE>::complex_t complex_t;
    typedef Element_type::type element_type; // 见 bridge_defs.h
    static const Impl IMPL = QXS;
    template <typename T>
    using aligned_allocator =
        aligned_allocator_offset_impl<T, alignment_size<IMPL>(), alignment_size<IMPL>()>;
    static const std::string class_name;

  protected:
    int m_nin;
    int m_nvol;
    int m_nex;
    element_type m_element_type;
    Bridge::VerboseLevel m_vl;

    std::size_t m_nsize;
    std::size_t m_nsize_off; // 含偏移的大小
    std::size_t m_nsizev;    // m_nsize/VLEN
    std::size_t m_offset;
    std::vector<real_t, aligned_allocator<real_t>> m_field;

    int m_size_unit;                                         //!< 归约单元大小
    int m_size_rem;                                          //!< nsize % m_size_unit
    std::size_t m_size_quot;                                 //!< nsize/m_size_unit
    std::vector<real_t, aligned_allocator<real_t>> m_reduce; //!< 归约用数组

  public:
    //! 无参构造函数
    AField() { init(0, 0, 0, Element_type::COMPLEX); }

    //! 构造函数
    AField(const int nin, const int nvol, const int nex,
           const element_type cmpl = Element_type::COMPLEX) {
        init(nin, nvol, nex, cmpl);
    }

    //! 复制构造函数
    AField(const AField<real_t, QXS> &w) {
        init(w.nin(), w.nvol(), w.nex(), w.field_element_type());
        copy(w);
    }

    //! 复制构造函数
    AField(const Field &w) {
        init(w.nin(), w.nvol(), w.nex(), w.field_element_type());
        copy(w);
    }

    //! 析构函数
    ~AField() { tidyup(); }

  private:
    // void init(const size_t nsize);
    void init(const int nin, const int nvol, const int nex, const element_type cmpl);

    void tidyup();

  public:
    // 重置对象。
    void reset(const int nin, const int nvol, const int nex,
               const element_type cmpl = Element_type::COMPLEX) {
        if (check_size(nin, nvol, nex) && (m_element_type == cmpl))
            return;

        init(nin, nvol, nex, cmpl);
    }

    //! 返回内部（格点上）自由度大小
    int nin() const { return m_nin; }

    //! 返回格点自由度大小
    int nvol() const { return m_nvol; }

    //! 返回外部自由度大小
    int nex() const { return m_nex; }

    //! 返回 element_type（实型或复型）。
    element_type field_element_type() const { return m_element_type; }

    //! 检查尺寸参数。
    bool check_size(const int nin, const int nvol, const int nex) const {
        bool chk = true;
        if ((m_nin != nin) || (m_nvol != nvol) || (m_nex != nex))
            chk = false;
        return chk;
    }

    bool check_size(const AField<REALTYPE, QXS> &w) const {
        bool chk = true;
        if ((m_nin != w.nin()) || (m_nvol != w.nvol()) || (m_nex != w.nex()))
            chk = false;
        return chk;
    }

    //! 数据元素的引用。待废弃。
    inline real_t &e(const int index) { return m_field[m_offset + index]; }

    //! 返回数组大小
    inline int size(void) const { return m_nsize; }

    //! 返回数组大小
    inline int ntot(void) const { return m_nsize; }

    real_t *ptr(int i) { return &m_field[m_offset + i]; }

    const real_t *ptr(int i) const { return &m_field[m_offset + i]; }

    complex_t *ptr_complex(int i) { return (complex_t *)&m_field[m_offset + 2 * i]; }

    const complex_t *ptr_complex(int i) const {
        return (const complex_t *)&m_field[m_offset + 2 * i];
    }

    //! 数据元素的引用
    real_t cmp(const int index) const { return m_field[m_offset + index]; }

    void set(const int index, const real_t a) { m_field[m_offset + index] = a; }

    void set(const real_t a);

    void copy(const Field &w);

    void copy(const AField<real_t, QXS> &w);

    void copy(const int ex, const AField<real_t, QXS> &w, const int ex_w);

    //! 此项待废弃。

    /*
    void copy(const int index,
              const AField<real_t, QXS>& w, const int index_w, const int size);
    */

    void axpy(const real_t, const AField<real_t, QXS> &);

    void axpy(const int ex, const real_t a, const AField<real_t, QXS> &w, const int ex_w);

    void axpy(const int ex, const real_t ar, const real_t ai, const AField<real_t, QXS> &w,
              const int ex_w);

    void axpy(const real_t ar, const real_t ai, const AField<real_t, QXS> &w);

    void aypx(const int ex, const real_t ar, const real_t ai, const AField<real_t, QXS> &w,
              const int ex_w);

    void aypx(const real_t ar, const real_t ai, const AField<real_t, QXS> &w);

    //! 此项待废弃。
    void axpy(const int index, const real_t a, const AField<real_t, QXS> &w, const int index_w,
              const int size);

    void aypx(const real_t, const AField<real_t, QXS> &);

    void scal(const real_t);

    void scal(const real_t, const real_t);

    real_t dot(const AField<real_t, QXS> &) const;

    void dotc(real_t &, real_t &, const AField<real_t, QXS> &) const;

    real_t norm2(void) const;
    real_t residual_norm2(const AField &rhs);

    void bicg_update_p(complex_t minus_omega, complex_t beta, const AField &v, const AField &r);
    real_t bicg_update_xr(complex_t omega, complex_t alpha, AField &r, const AField &p,
                          const AField &t);

    complex_t dotc_and_norm2(real_t &, real_t &, const AField<real_t, QXS> &) const;
};

#endif
