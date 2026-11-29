/*!
    @file    bridgeQXS_Clover.h
    @brief   BridgeQXS Clover 内核的接口声明
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef BRIDGEQXS_CLOVER_INCLUDED
#define BRIDGEQXS_CLOVER_INCLUDED

namespace BridgeQXS {
#ifdef CHIRAL_ROTATION








#endif

void mult_clover_bulk_dirac(double *v2, double *up, double *ct, double *v1, double kappa, int *bc,
                            int *Nsize, int *do_comm);

void mult_clover_bulk_dirac_chrot(double *v2, double *up, double *ct, double *v1, double kappa,
                                  int *bc, int *Nsize, int *do_comm);

void mult_clover_dd_dirac(double *v2, double *up, double *ct, double *v1, double kappa, int *bc,
                          int *Nsize, int *block_size, int ieo);

void mult_clover_dd_dirac_chrot(double *v2, double *up, double *ct, double *v1, double kappa,
                                int *bc, int *Nsize, int *block_size, int ieo);

void mult_clover_bulk_dirac(float *v2, float *up, float *ct, float *v1, float kappa, int *bc,
                            int *Nsize, int *do_comm);

void mult_clover_bulk_dirac_chrot(float *v2, float *up, float *ct, float *v1, float kappa, int *bc,
                                  int *Nsize, int *do_comm);

void mult_clover_dd_dirac(float *v2, float *up, float *ct, float *v1, float kappa, int *bc,
                          int *Nsize, int *block_size, int ieo);

void mult_clover_dd_dirac_chrot(float *v2, float *up, float *ct, float *v1, float kappa, int *bc,
                                int *Nsize, int *block_size, int ieo);

void sap_minres_dd_dirac(double *x, double *r, double *p, const double *b, double *up, double *ct,
                         double kappa, int *bc, int *Nsize, int *block_size, int ieo, int niter);

void sap_minres_dd_dirac_chrot(double *x, double *r, double *p, const double *b, double *up,
                               double *ct, double *ct_inv, double kappa, int *bc, int *Nsize,
                               int *block_size, int ieo, int niter);

void sap_minres_dd_dirac(float *x, float *r, float *p, const float *b, float *up, float *ct,
                         float kappa, int *bc, int *Nsize, int *block_size, int ieo, int niter);

void sap_minres_dd_dirac_chrot(float *x, float *r, float *p, const float *b, float *up, float *ct,
                               float *ct_inv, float kappa, int *bc, int *Nsize, int *block_size,
                               int ieo, int niter);

void mult_clover_bulk_eo_dirac(double *v2, double *up, double *ct, double *v1, double kappa,
                               int *bc, int *Nsize, int *do_comm, int *block_size, int jeo_out);

void mult_clover_bulk_eo_dirac_chrot(double *v2, double *up, double *ct, double *v1, double kappa,
                                     int *bc, int *Nsize, int *do_comm, int *block_size,
                                     int jeo_out);

void mult_clover_bulk_eo_dirac(float *v2, float *up, float *ct, float *v1, float kappa, int *bc,
                               int *Nsize, int *do_comm, int *block_size, int jeo_out);

void mult_clover_bulk_eo_dirac_chrot(float *v2, float *up, float *ct, float *v1, float kappa,
                                     int *bc, int *Nsize, int *do_comm, int *block_size,
                                     int jeo_out);
} // 命名空间 BridgeQXS
#endif
