/**
 * @file device_triangle_window_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the triangle-window tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/triangle_window_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _TRIANGLE_WINDOW_TCF_ ((struct triangle_window_tcf*)tcf)
#define _TRIANGLE_WINDOW_TCF_SRC_ ((struct triangle_window_tcf*)tcf_src)
#define _TRIANGLE_WINDOW_TCF_DST_ ((struct triangle_window_tcf*)tcf_dst)
#define _TRIANGLE_WINDOW_SETUP_ ((struct setup_definition*)setup)
#define _TRIANGLE_WINDOW_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_triangle_window_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct triangle_window_tcf));
    return tcf;
}

void device_triangle_window_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct triangle_window_tcf));
    _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_TCF_DST_->initialDensityMatrix,dcmplx,_TRIANGLE_WINDOW_TCF_SRC_->nF*_TRIANGLE_WINDOW_TCF_SRC_->nF,sizeof(dcmplx));
    memcpy(_TRIANGLE_WINDOW_TCF_DST_->initialDensityMatrix,_TRIANGLE_WINDOW_TCF_SRC_->initialDensityMatrix,_TRIANGLE_WINDOW_TCF_SRC_->nF*_TRIANGLE_WINDOW_TCF_SRC_->nF*sizeof(dcmplx));
    return;
}

void device_triangle_window_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_TRIANGLE_WINDOW_TCF_->initialDensityMatrix); _TRIANGLE_WINDOW_TCF_->initialDensityMatrix = NULL;
    free(_TRIANGLE_WINDOW_TCF_); tcf = NULL;
    return;
}

void device_triangle_window_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {
   
    // // ! The Triangle window is defined by the following formula...
    // // ! C_{AP_{kl}}(t) = A_{mn} <P_{mnkl}(Ge, Ge(t))>
    // // ! and this can be further written into the following form...
    // // ! C_{AP_{kl}}(t) = <G_{kl,pop-x}(Ge) P_{kl,pop-x}(Ge(t))> + <G_{kl,coh-x}(Ge) P_{kl,coh-x}(Ge(t))>
    // // ! G_{kl,pop-x}(Ge) = A_{mn} \delta_{mn}                                      0-th element of auxiliary initial condition weight
    // // ! G_{kl,coh-x}(Ge) = A_{mn} (1-\delta_{mn}) * (12/5) * K^CMM_{mn}(Ge)        1-st element of auxiliary initial condition weight
    // // ! P_{kk.pop-pop}(Ge(t)) = I^{-1} K^{bin}_{kk}(Ge(t)),            K^{bin}_{kk}(Ge(t)) = 1_{M^bin_k}(Ge(t))        M^bin_k(Ge(t): |g_m(t)|>=sqrt(2), |g_{k\neq m}(t)|<=sqrt(2)
    // // ! P_{k\neq l,pop-coh}(Ge(t)) = K^{CMM}_{lk}(Ge(t))
    // // ! P_{kl,coh-x}(Ge(t)) = K^{CMM}_{lk}(Ge(t))

    double _tmpNormalization = 0.0;
    dcmplx* targetElectronicg = ((_TRIANGLE_WINDOW_TCF_->representation==_REPRESENTATION_DIABATIC)?(_TRIANGLE_WINDOW_DYNVAR_->locdiabElectronicg):(_TRIANGLE_WINDOW_DYNVAR_->locadiaElectronicg));
    dcmplx tmp_result1, tmp_result2;

    // ! Terms
    for(int em = 0; em < _TRIANGLE_WINDOW_TCF_->nF; em++) {
        for(int en = 0; en < _TRIANGLE_WINDOW_TCF_->nF; en++) {
            if(em != en) {
                // ! Off-diagonal
                tmp_result1 = 0.5*(targetElectronicg[em]*conj(targetElectronicg[en]));
                tmp_result2 = tmp_result1;
            } else {
                // ! Diagonal
                int _tmpFlag = 0;
                if(cabs(targetElectronicg[em]) >= sqrt(2.0)) {
                    _tmpFlag = 1;
                    for(int ek = 0; ek < _TRIANGLE_WINDOW_TCF_->nF; ek++) {
                        if(ek != em) {
                            if(cabs(targetElectronicg[ek]) > sqrt(2.0)) {
                                _tmpFlag = 0;
                            }
                        }
                    }
                }
                if(_tmpFlag) {
                    tmp_result1 = 1.0;
                } else {
                    tmp_result1 = 0.0;
                }
                tmp_result2 = 0.5*(targetElectronicg[em]*conj(targetElectronicg[en])) - _TRIANGLE_WINDOW_TCF_->gamma;
                _tmpNormalization += tmp_result1;
            }
            tmp_result2 = 0.0; // ! HERE we use debug settings to force tcf_result2 = 0.0.
            // // TODO. Fix the code to fit the non-zero off-diagonal initial DM case.
            tcf_result[2*(em*_TRIANGLE_WINDOW_TCF_->nF+en)] = creal(tmp_result1*_TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[0]+tmp_result2*_TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[1]);
            tcf_result[2*(em*_TRIANGLE_WINDOW_TCF_->nF+en)+1] = cimag(tmp_result1*_TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[0]+tmp_result2*_TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[1]);
        }
    }
    tcf_result[2*_TRIANGLE_WINDOW_TCF_->nF*_TRIANGLE_WINDOW_TCF_->nF] = _tmpNormalization;

    return;
}

void device_triangle_window_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {

    // // ! If the auxiliary initial condition weight is not allocated, we allocate the memory (and it will be freed by the deallocator of the dynamical variables)
    if(_TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight == NULL) {
        _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight,dcmplx,2, sizeof(dcmplx));
    }

    // // ! We calculate the initial weight...
    // // ! The Triangle window's weight is defined by the following formula...
    // // ! G_{kl,pop-x}(Ge) = A_{mn} \delta_{mn}                                      0-th element of auxiliary initial condition weight
    // // ! G_{kl,coh-x}(Ge) = A_{mn} (1-\delta_{mn}) * (12/5) * K^CMM_{mn}(Ge)        1-st element of auxiliary initial condition weight

    dcmplx* targetElectronicg = ((_TRIANGLE_WINDOW_TCF_->representation==_REPRESENTATION_DIABATIC)?(_TRIANGLE_WINDOW_DYNVAR_->locdiabElectronicg):(_TRIANGLE_WINDOW_DYNVAR_->locadiaElectronicg));
    _TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[0] = 0.0;
    _TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[1] = 0.0;
    for(int em = 0; em < _TRIANGLE_WINDOW_TCF_->nF; em++) {
        for(int en = 0; en < _TRIANGLE_WINDOW_TCF_->nF; en++) {
            if(em == en) {
                _TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[0] += _TRIANGLE_WINDOW_TCF_->initialDensityMatrix[em*_TRIANGLE_WINDOW_TCF_->nF+en];
            } else {
                _TRIANGLE_WINDOW_DYNVAR_->loc_auxiliary_initial_condition_weight[1] += 12.0/5.0*_TRIANGLE_WINDOW_TCF_->initialDensityMatrix[em*_TRIANGLE_WINDOW_TCF_->nF+en]*0.5*targetElectronicg[em]*conj(targetElectronicg[en]);
            }
        }
    }

    return;

}