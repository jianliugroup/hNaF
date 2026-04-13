/**
 * @file device_runeson_manolopoulos_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the runeson-manolopoulos tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/runeson_manolopoulos_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _RUNESON_MANOLOPOULOS_TCF_ ((struct runeson_manolopoulos_tcf*)tcf)
#define _RUNESON_MANOLOPOULOS_TCF_SRC_ ((struct runeson_manolopoulos_tcf*)tcf_src)
#define _RUNESON_MANOLOPOULOS_TCF_DST_ ((struct runeson_manolopoulos_tcf*)tcf_dst)
#define _RUNESON_MANOLOPOULOS_SETUP_ ((struct setup_definition*)setup)
#define _RUNESON_MANOLOPOULOS_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_runeson_manolopoulos_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct runeson_manolopoulos_tcf));
    return tcf;
}

void device_runeson_manolopoulos_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct runeson_manolopoulos_tcf));
    return;
}

void device_runeson_manolopoulos_tcf_deallocator(
    void* tcf
) {
    free(_RUNESON_MANOLOPOULOS_TCF_); tcf = NULL;
    return;
}

void device_runeson_manolopoulos_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    dcmplx* targetElectronicg = ((_RUNESON_MANOLOPOULOS_TCF_->representation==_REPRESENTATION_DIABATIC)?(_RUNESON_MANOLOPOULOS_DYNVAR_->locdiabElectronicg):(_RUNESON_MANOLOPOULOS_DYNVAR_->locadiaElectronicg));
    dcmplx tmp_result;

    // ! Rescale when the ic/dyn g does not live on gamma = 0. In the original MASH_RM and NAF(cv)_RM, _radius2 = 1 is satisfied.
    double _radius2 = 0.0;
    for(int em = 0; em < _RUNESON_MANOLOPOULOS_TCF_->nF; em++) {
        _radius2 += creal(targetElectronicg[em])*creal(targetElectronicg[em])+cimag(targetElectronicg[em])*cimag(targetElectronicg[em]);
    }
    _radius2 = _radius2/2.0;
    
    for(int em = 0; em < _RUNESON_MANOLOPOULOS_TCF_->nF; em++) {
        for(int en = 0; en < _RUNESON_MANOLOPOULOS_TCF_->nF; en++) {
            tmp_result = 0.5*(1.0+_RUNESON_MANOLOPOULOS_TCF_->nF*_RUNESON_MANOLOPOULOS_TCF_->gamma)*targetElectronicg[em]*conj(targetElectronicg[en])/_radius2 - ((em==en)?_RUNESON_MANOLOPOULOS_TCF_->gamma:0.0);
            tmp_result *= (*(_RUNESON_MANOLOPOULOS_DYNVAR_->loc_initial_condition_weight));
            tcf_result[2*(em*_RUNESON_MANOLOPOULOS_TCF_->nF+en)] = creal(tmp_result);
            tcf_result[2*(em*_RUNESON_MANOLOPOULOS_TCF_->nF+en)+1] = cimag(tmp_result);
        }
    }
    return;
    
}

void device_runeson_manolopoulos_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {
    return;
}