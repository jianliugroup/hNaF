/**
 * @file device_uniform_domination_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the uniform_domination tcf on device
 * @version 0.1
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/uniform_domination_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _UNIFORM_DOMINATION_TCF_ ((struct uniform_domination_tcf*)tcf)
#define _UNIFORM_DOMINATION_TCF_SRC_ ((struct uniform_domination_tcf*)tcf_src)
#define _UNIFORM_DOMINATION_TCF_DST_ ((struct uniform_domination_tcf*)tcf_dst)
#define _UNIFORM_DOMINATION_SETUP_ ((struct setup_definition*)setup)
#define _UNIFORM_DOMINATION_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_uniform_domination_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct uniform_domination_tcf));
    return tcf;
}

void device_uniform_domination_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct uniform_domination_tcf));
    return;
}

void device_uniform_domination_tcf_deallocator(
    void* tcf
) {
    free(_UNIFORM_DOMINATION_TCF_); tcf = NULL;
    return;
}

void device_uniform_domination_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    dcmplx* targetElectronicg = ((_UNIFORM_DOMINATION_TCF_->representation==_REPRESENTATION_DIABATIC)?(_UNIFORM_DOMINATION_DYNVAR_->locdiabElectronicg):(_UNIFORM_DOMINATION_DYNVAR_->locadiaElectronicg));
    dcmplx tmp_result;

    double _tmp_maxAction = 0.0, _tmp_curAction;
    int _tmp_maxActionIndex = 0;
    for(int em = 0; em < _UNIFORM_DOMINATION_TCF_->nF; em++) {
        _tmp_curAction = creal(targetElectronicg[em])*creal(targetElectronicg[em])+cimag(targetElectronicg[em])*cimag(targetElectronicg[em]);
        if(_tmp_curAction > _tmp_maxAction) {
            _tmp_maxAction = _tmp_curAction;
            _tmp_maxActionIndex = em;
        }
    }
    
    double tcf_invKernelA = (1.0+_UNIFORM_DOMINATION_TCF_->nF)/2.0/(1.0+_UNIFORM_DOMINATION_TCF_->nF*_UNIFORM_DOMINATION_TCF_->gamma)/(1.0+_UNIFORM_DOMINATION_TCF_->nF*_UNIFORM_DOMINATION_TCF_->gamma);
    for(int em = 0; em < _UNIFORM_DOMINATION_TCF_->nF; em++) {
        for(int en = 0; en < _UNIFORM_DOMINATION_TCF_->nF; en++) {
            if(em != en) {
                tmp_result = tcf_invKernelA*targetElectronicg[em]*conj(targetElectronicg[en]);
            } else {
                tmp_result = (em == _tmp_maxActionIndex) ? 1.0 : 0.0;
            }
            tmp_result *= (*(_UNIFORM_DOMINATION_DYNVAR_->loc_initial_condition_weight));
            tcf_result[2*(em*_UNIFORM_DOMINATION_TCF_->nF+en)] = creal(tmp_result);
            tcf_result[2*(em*_UNIFORM_DOMINATION_TCF_->nF+en)+1] = cimag(tmp_result);
        }
    }
    return;
    
}

void device_uniform_domination_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {
    return;
}