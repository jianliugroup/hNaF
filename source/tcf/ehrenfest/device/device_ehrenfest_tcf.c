/**
 * @file device_ehrenfest_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the ehrenfest tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/ehrenfest_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _EHRENFEST_TCF_ ((struct ehrenfest_tcf*)tcf)
#define _EHRENFEST_TCF_SRC_ ((struct ehrenfest_tcf*)tcf_src)
#define _EHRENFEST_TCF_DST_ ((struct ehrenfest_tcf*)tcf_dst)
#define _EHRENFEST_SETUP_ ((struct setup_definition*)setup)
#define _EHRENFEST_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_ehrenfest_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct ehrenfest_tcf));
    return tcf;
}

void device_ehrenfest_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct ehrenfest_tcf));
    return;
}

void device_ehrenfest_tcf_deallocator(
    void* tcf
) {
    free(_EHRENFEST_TCF_); tcf = NULL;
    return;
}

void device_ehrenfest_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    dcmplx* targetElectronicg = ((_EHRENFEST_TCF_->representation==_REPRESENTATION_DIABATIC)?(_EHRENFEST_DYNVAR_->locdiabElectronicg):(_EHRENFEST_DYNVAR_->locadiaElectronicg));
    dcmplx tmp_result;
    for(int em = 0; em < _EHRENFEST_TCF_->nF; em++) {
        for(int en = 0; en < _EHRENFEST_TCF_->nF; en++) {
            tmp_result = 0.5*targetElectronicg[em]*conj(targetElectronicg[en]);
            tcf_result[(em*_EHRENFEST_TCF_->nF+en)*2] = creal(tmp_result);
            tcf_result[(em*_EHRENFEST_TCF_->nF+en)*2+1] = cimag(tmp_result);
        }
    }

    return;
}

void device_ehrenfest_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {
    return;
}
