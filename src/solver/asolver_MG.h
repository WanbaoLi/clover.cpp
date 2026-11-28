/*!

        @file    asolver_MG.h

        @brief   Multigrid solver

        @author  KANAMORI Issaku (kanamori)
                 $LastChangedBy: matufuru $

        @date    $LastChangedDate: 2023-03-20 10:52:44 +0900 (2023年03月20日 (月)) $

        @version $LastChangedRevision: 2499 $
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

// FineField follows the requested outer precision. Setup and coarse correction use FP32.
template <typename FineField> class ASolver_MG : public ASolver<FineField> {
  public:
    typedef typename FineField::real_t real_t;
    using SetupField = AField<float, FineField::IMPL>;
    // fopr types: should be given in the .cpp file

    // solver types: should be given in the .cpp file

    // index

    using ASolver<FineField>::m_vl;
    static const std::string class_name;

  protected:
    // preconditinor: I am the owener
    unique_ptr<APrecond_MG<FineField, SetupField>> m_prec_mg;
    std::vector<int> m_sap_block_size;

    // fine grid fermion operators: only references
    AFopr<FineField> *m_afopr_fineD;     // assumes double prec.
    AFopr_dd<SetupField> *m_afopr_fineF; //  a block version is required

    // coarse grid fermion operator: I am the owner
    unique_ptr<AFopr<SetupField>> m_afopr_coarse;

    // solvers: I am the owner
    unique_ptr<ASolver<SetupField>> m_asolver_coarse;
    unique_ptr<ASolver<SetupField>> m_asolver_smoother;
    unique_ptr<ASolver<FineField>> m_outer_solver;

    // multigrid converter: I am the owner
    unique_ptr<MultiGrid<SetupField, SetupField>> m_multigrid;

    int m_Niter;        //!< maximum iteration number.
    real_t m_Stop_cond; //!< stopping criterion (squared).
    int m_Nconv;        //!< iteratoin number to calculate flop

    int m_nvec;   //!< number of testvectors
    int m_nsetup; //!< setup iterations

    static constexpr int m_min_res_iter = 6;
    int m_smoother_niter;
    int m_smoother_stop_cond;

    Parameters m_params_asolver_coarse; //!< parameters for coarse grid solver
    Parameters m_params_asolver_outer;  //!< parameters for outer solver
    //  Parameters m_params_fopr_dd;         //!< parameters for fopr, used to generated dd op.

    std::string m_mode; //! set "D" for colver (default), "DdagD" for domainwall

    //! to remember convergence iteration to provide flop count.
    int m_nconv;

    //! calling constructor without fermion operator is forbidden.
    // ASolver_MG(){ };

    //! working vectors.
    FineField m_vec_work;

  public:
    //! constructor.
    ASolver_MG() : m_Niter(0), m_Stop_cond(0.0L) { this->init(); }

    //! destructor.
    ~ASolver_MG() { this->tidyup(); }

    //! setting parameters by a Parameter object.
    void set_parameters(const Parameters &params);

    //! setting parameters by a Parameter object.
    void set_parameters_level0(const Parameters &params);

    //! setting parameters by a Parameter object.
    void set_parameters_level1(const Parameters &params);

    //! setting parameters.
    void set_parameters(const int Niter, const real_t Stop_cond,
                        const std::vector<int> &sap_block_size, const int nvec);

    void set_parameters(const int Niter, const real_t Stop_cond, const std::string &outer_vlevel,
                        const std::vector<int> &sap_block_size, const int nvec, const int nsetup,
                        const int coarse_niter, const real_t coarse_stop_cond,
                        const std::string &coarse_vlevel, const int smoother_niter,
                        const real_t smoother_stop_cond);

    //! setup
    void run_setup();
    void run_setup(std::vector<SetupField> &testvec_work);
    void run_setup_initial(std::vector<SetupField> &testvec_work);
    void run_setup_iterative(int niter, std::vector<SetupField> &testvec_work);

    //! solver main.
    void solve(FineField &xq, const FineField &b, int &nconv, real_t &diff);

    //! returns the pointer to the fermion operator.
    AFopr<FineField> *get_fopr() { return m_afopr_fineD; }
    AFopr<FineField> *get_foprD() { return m_afopr_fineD; }
    AFopr_dd<SetupField> *get_foprF() { return m_afopr_fineF; }

    AFopr<SetupField> *get_fopr_coarse() { return m_afopr_coarse.get(); }

    // ! set fopr
    void set_foprD(AFopr<FineField> *foprD);

    void set_foprF(AFopr_dd<SetupField> *foprF);

    void set_lattice(const vector<int> &sap_block_size);

    // ! initialize internal solvers
    void init_solver(std::string mode);

    // ! initialize internal solvers
    void init_solver() { init_solver("D"); }

    //! returns the floating point operation count.
    double flop_count();

    //! returns the floating point operation count [setup].
    double flop_count_setup();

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

#endif // include gurad
