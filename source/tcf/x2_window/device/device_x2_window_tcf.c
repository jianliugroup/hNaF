/**
 * @file device_x2_window_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the x2-window tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/x2_window_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _X2_WINDOW_TCF_ ((struct x2_window_tcf*)tcf)
#define _X2_WINDOW_TCF_SRC_ ((struct x2_window_tcf*)tcf_src)
#define _X2_WINDOW_TCF_DST_ ((struct x2_window_tcf*)tcf_dst)
#define _X2_WINDOW_SETUP_ ((struct setup_definition*)setup)
#define _X2_WINDOW_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_x2_window_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct x2_window_tcf));
    return tcf;
}

void device_x2_window_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct x2_window_tcf));
    return;
}

void device_x2_window_tcf_deallocator(
    void* tcf
) {
    free(_X2_WINDOW_TCF_); tcf = NULL;
    return;
}

void device_x2_window_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    // ! The x2 window TCF is defined by the following formula...
    // ! Diagonal term: K^{-1}_{nn} = N^{-1} \theta(|g_n|^2/2 - 1) |n><n|
    // ! Off-diagonal term: Meyer-miller
    // ! N = F(F\gamma / (1+F\gamma))^{F-1}
    // ! Note that an extra normalization factor is required, i.e., Tr[IK^{-1}] = \sum_{n} K^{-1}_{nn}
    
    double _tmpN = _X2_WINDOW_DYNVAR_->nF * pow(_X2_WINDOW_DYNVAR_->nF*_X2_WINDOW_TCF_->gamma/(1.0+_X2_WINDOW_DYNVAR_->nF*_X2_WINDOW_TCF_->gamma),_X2_WINDOW_DYNVAR_->nF-1);
    double _tmpNormalization = 0.0;
    dcmplx* targetElectronicg = ((_X2_WINDOW_TCF_->representation==_REPRESENTATION_DIABATIC)?(_X2_WINDOW_DYNVAR_->locdiabElectronicg):(_X2_WINDOW_DYNVAR_->locadiaElectronicg));
    dcmplx tmp_result;

    // ! Terms
    for(int em = 0; em < _X2_WINDOW_TCF_->nF; em++) {
        for(int en = 0; en < _X2_WINDOW_TCF_->nF; en++) {
            if(em != en) {
                // ! Off-diagonal
                tmp_result = 0.5*(targetElectronicg[em]*conj(targetElectronicg[en]));
                tmp_result *= _X2_WINDOW_DYNVAR_->loc_initial_condition_weight[0];
            } else {
                // ! Diagonal
                if(cabs(targetElectronicg[em]) > sqrt(2.0)) {
                    tmp_result = 1.0 / _tmpN;
                } else {
                    tmp_result = 0.0;
                }
                tmp_result *= _X2_WINDOW_DYNVAR_->loc_initial_condition_weight[0];
                _tmpNormalization += tmp_result;
            }
            tcf_result[2*(em*_X2_WINDOW_TCF_->nF+en)] = creal(tmp_result);
            tcf_result[2*(em*_X2_WINDOW_TCF_->nF+en)+1] = cimag(tmp_result);
        }
    }
    tcf_result[2*_X2_WINDOW_TCF_->nF*_X2_WINDOW_TCF_->nF] = _tmpNormalization;

    return;
}

void device_x2_window_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {

    return;

}