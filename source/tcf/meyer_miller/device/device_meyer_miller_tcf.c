/**
 * @file device_meyer_miller_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the meyer-miller tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/meyer_miller_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MEYER_MILLER_TCF_ ((struct meyer_miller_tcf*)tcf)
#define _MEYER_MILLER_TCF_SRC_ ((struct meyer_miller_tcf*)tcf_src)
#define _MEYER_MILLER_TCF_DST_ ((struct meyer_miller_tcf*)tcf_dst)
#define _MEYER_MILLER_SETUP_ ((struct setup_definition*)setup)
#define _MEYER_MILLER_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_meyer_miller_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct meyer_miller_tcf));
    return tcf;
}

void device_meyer_miller_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct meyer_miller_tcf));
    return;
}

void device_meyer_miller_tcf_deallocator(
    void* tcf
) {
    free(_MEYER_MILLER_TCF_); tcf = NULL;
    return;
}

void device_meyer_miller_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    double tcf_invKernelA = (1.0+_MEYER_MILLER_TCF_->nF)/2.0/(1.0+_MEYER_MILLER_TCF_->nF*_MEYER_MILLER_TCF_->gamma)/(1.0+_MEYER_MILLER_TCF_->nF*_MEYER_MILLER_TCF_->gamma);
    double tcf_invKernelB = (1.0-_MEYER_MILLER_TCF_->gamma)/(1.0+_MEYER_MILLER_TCF_->nF*_MEYER_MILLER_TCF_->gamma);
    dcmplx* targetElectronicg = ((_MEYER_MILLER_TCF_->representation==_REPRESENTATION_DIABATIC)?(_MEYER_MILLER_DYNVAR_->locdiabElectronicg):(_MEYER_MILLER_DYNVAR_->locadiaElectronicg));
    dcmplx tmp_result;
    for(int em = 0; em < _MEYER_MILLER_TCF_->nF; em++) {
        for(int en = 0; en < _MEYER_MILLER_TCF_->nF; en++) {
            tmp_result = tcf_invKernelA*targetElectronicg[em]*conj(targetElectronicg[en]) - ((em==en)?tcf_invKernelB:0.0);
            tmp_result *= *(_MEYER_MILLER_DYNVAR_->loc_initial_condition_weight);
            tcf_result[(em*_MEYER_MILLER_TCF_->nF+en)*2] = creal(tmp_result);
            tcf_result[(em*_MEYER_MILLER_TCF_->nF+en)*2+1] = cimag(tmp_result);
        }
    }

    return;
}

void device_meyer_miller_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {
    return;
}