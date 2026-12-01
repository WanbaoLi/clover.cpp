/*!

    @file    asolver_MG.h

    @brief   多重网格求解器

    @author  KANAMORI Issaku (kanamori)
*/
#ifndef ASOLVER_MG_H
#define ASOLVER_MG_H

#include <cstdio>
#include <cstdlib>
#include <vector>
using std::vector;
#include <string>
using std::string;

#include "solver/asolver.h"
#include "operator/afopr.h"
#include "operator/afopr_dd.h"
#include "solver/aprecond_MG.h"
#include "field/afield_base.h"
#include "solver/MultiGrid.h"

// FineField 沿用外层请求的精度，setup 与粗格点修正使用 FP32。
template <typename FineField> class ASolver_MG : public ASolver<FineField> {
public:
    typedef typename FineField::real_t real_t;
    using SetupField = AField<float, FineField::IMPL>;
    // fopr 类型：应在 .cpp 文件中给出

    // 求解器类型：应在 .cpp 文件中给出

    // 索引

    using ASolver<FineField>::m_vl;
    static const std::string class_name;

protected:
    // 预条件器：由本类持有
    unique_ptr<APrecond_MG<FineField, SetupField>> m_prec_mg;
    std::vector<int> m_sap_block_size;

    // 细格点费米子算符：仅持有引用
    AFopr<FineField> *m_afopr_fineD;     // 假定为双精度
    AFopr_dd<SetupField> *m_afopr_fineF; // 需要分块版本

    // 粗格点费米子算符：由本类持有
    unique_ptr<AFopr<SetupField>> m_afopr_coarse;
    unique_ptr<AFopr_Clover_coarse_eo<SetupField>> m_afopr_coarse_eo;

    // 求解器：由本类持有
    unique_ptr<ASolver<SetupField>> m_asolver_coarse;
    unique_ptr<ASolver<SetupField>> m_asolver_smoother;
    unique_ptr<ASolver<FineField>> m_outer_solver;

    // 多重网格转换器：由本类持有
    unique_ptr<MultiGrid<SetupField, SetupField>> m_multigrid;

    int m_Niter;        //!< 最大迭代次数。
    real_t m_Stop_cond; //!< 停止判据（平方）。
    int m_Nconv;        //!< 用于计算浮点运算次数的迭代数

    int m_nvec;   //!< 测试向量数
    int m_nsetup; //!< setup 迭代次数

    static constexpr int m_min_res_iter = 4;
    int m_smoother_niter;
    int m_smoother_stop_cond;

    Parameters m_params_asolver_coarse; //!< 粗格点求解器参数
    Parameters m_params_asolver_outer;  //!< 外层求解器参数
    //  Parameters m_params_fopr_dd;         //!< parameters for fopr, used to generated dd op.

    std::string m_mode; //! Clover 取 "D"（默认），Domain Wall 取 "DdagD"

    //! 记录收敛时的迭代次数，用于计算浮点运算次数。
    int m_nconv;

    //! 禁止调用不带费米子算符的构造函数。
    // ASolver_MG(){ };

    //! 工作向量。
    FineField m_vec_work;

public:
    //! 构造函数。
    ASolver_MG() : m_Niter(0), m_Stop_cond(0.0L) { this->init(); }

    //! 析构函数。
    ~ASolver_MG() { this->tidyup(); }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 通过 Parameter 对象设置参数。
    void set_parameters_level0(const Parameters &params);

    //! 通过 Parameter 对象设置参数。
    void set_parameters_level1(const Parameters &params);

    //! 设置参数。
    void set_parameters(const int Niter, const real_t Stop_cond,
                        const std::vector<int> &sap_block_size, const int nvec);

    void set_parameters(const int Niter, const real_t Stop_cond, const std::string &outer_vlevel,
                        const std::vector<int> &sap_block_size, const int nvec, const int nsetup,
                        const int coarse_niter, const real_t coarse_stop_cond,
                        const std::string &coarse_vlevel, const int smoother_niter,
                        const real_t smoother_stop_cond);

    //! setup
    void run_setup();
    // Rebuild the coarse operator after updating the fine gauge, using the current basis.
    void refresh_coarse_operator();
    // Apply one adaptive setup iteration to the current basis on the current gauge.
    void improve_setup_basis();
    // Copy a compatible setup basis, then project this hierarchy's fine operator.
    void reuse_basis_from(const ASolver_MG &source, double hopping_ratio = 0.0);
    void run_setup(std::vector<SetupField> &testvec_work);
    void run_setup_initial(std::vector<SetupField> &testvec_work);
    void run_setup_iterative(int niter, std::vector<SetupField> &testvec_work);

    //! 求解主流程。
    void solve(FineField &xq, const FineField &b, int &nconv, real_t &diff);
    void solve_batch(FineField *const *xs, const FineField *const *bs, int nrhs, int nconvs[], real_t diffs[], int iters_out[]);

    //! 返回费米子算符指针。
    AFopr<FineField> *get_fopr() { return m_afopr_fineD; }
    AFopr<FineField> *get_foprD() { return m_afopr_fineD; }
    AFopr_dd<SetupField> *get_foprF() { return m_afopr_fineF; }

    AFopr<SetupField> *get_fopr_coarse() { return m_afopr_coarse.get(); }

    // ! 设置 fopr
    void set_foprD(AFopr<FineField> *foprD);

    void set_foprF(AFopr_dd<SetupField> *foprF);

    void set_lattice(const vector<int> &sap_block_size);

    // ! 初始化内部求解器
    void init_solver(std::string mode);

    // ! 初始化内部求解器
    void init_solver() { init_solver("D"); }

    //! 返回浮点运算次数。
    double flop_count();

    //! 返回浮点运算次数 [setup]。
    double flop_count_setup();

    void solve_with_guess(FineField &x, const FineField &b, int &nconv, real_t &diff);
    int outer_iterations() const;
    void reset_flop_count();

protected:
    void init_coarse_grid();

    void init(void);

    void tidyup(void);

    void solve_MG_init(real_t &rrp, real_t &rr);

    void solve_MG_step(real_t &rrp, real_t &rr);

    std::vector<int> m_coarse_lattice;

    unique_ptr<Timer> m_timer_gramschmidt;
    unique_ptr<Timer> m_timer_generate_coarse_op;
};

#endif // 头文件保护
