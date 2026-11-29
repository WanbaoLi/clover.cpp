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
} // 命名空间 BridgeQXS
#endif
