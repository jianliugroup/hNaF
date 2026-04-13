/**
 * @file device_ehrenfest_count_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the ehrenfest-count tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/ehrenfest_count_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"
#include "../../../../include/dynamics/dynamics_kernel.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _EHRENFEST_COUNT_TCF_ ((struct ehrenfest_count_tcf*)tcf)
#define _EHRENFEST_COUNT_TCF_SRC_ ((struct ehrenfest_count_tcf*)tcf_src)
#define _EHRENFEST_COUNT_TCF_DST_ ((struct ehrenfest_count_tcf*)tcf_dst)
#define _EHRENFEST_COUNT_SETUP_ ((struct setup_definition*)setup)
#define _EHRENFEST_COUNT_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_ehrenfest_count_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct ehrenfest_count_tcf));
    return tcf;
}

void device_ehrenfest_count_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct ehrenfest_count_tcf));
    return;
}

void device_ehrenfest_count_tcf_deallocator(
    void* tcf
) {
    free(_EHRENFEST_COUNT_TCF_); tcf = NULL;
    return;
}

void device_ehrenfest_count_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    if(_EHRENFEST_COUNT_TCF_->representation == _REPRESENTATION_DIABATIC) {
        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _REPRESENTATION_DIABATIC,
            _REPRESENTATION_ADIABATIC
        );
    }

    // NOTE only the adiabatic electronic g is used here
    dcmplx* targetElectronicg = _EHRENFEST_COUNT_DYNVAR_->locadiaElectronicg;

    dcmplx *_tmp_adiabatic_tcf, *_tmp_buffer;
    _SAFE_MALLOC_DEVICE_( _tmp_adiabatic_tcf, dcmplx, _EHRENFEST_COUNT_TCF_->nF*_EHRENFEST_COUNT_TCF_->nF, sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_( _tmp_buffer, dcmplx, _EHRENFEST_COUNT_TCF_->nF*_EHRENFEST_COUNT_TCF_->nF, sizeof(dcmplx));

    for(int em = 0; em < _EHRENFEST_COUNT_TCF_->nF; em++) {
        for(int en = 0; en < _EHRENFEST_COUNT_TCF_->nF; en++) {
            _tmp_adiabatic_tcf[em*_EHRENFEST_COUNT_TCF_->nF+en] = 0.5*targetElectronicg[em]*conj(targetElectronicg[en]);
        }
    }

    for(int em = 0; em < _EHRENFEST_COUNT_TCF_->nF; em++) {
        _tmp_adiabatic_tcf[em*_EHRENFEST_COUNT_TCF_->nF+em] = ((em == _EHRENFEST_COUNT_DYNVAR_->locActiveState)?1.0:0.0);
    }

    if(_EHRENFEST_COUNT_TCF_->representation == _REPRESENTATION_ADIABATIC) {

        for(int em = 0; em < _EHRENFEST_COUNT_TCF_->nF; em++) {
            for(int en = 0; en < _EHRENFEST_COUNT_TCF_->nF; en++) {
                tcf_result[2*(em*_EHRENFEST_COUNT_TCF_->nF+en)] = creal(_tmp_adiabatic_tcf[em*_EHRENFEST_COUNT_TCF_->nF+en]);
                tcf_result[2*(em*_EHRENFEST_COUNT_TCF_->nF+en)+1] = cimag(_tmp_adiabatic_tcf[em*_EHRENFEST_COUNT_TCF_->nF+en]);
            }
        }

    } else {

        // Diabatic rotation from adiabatic
        for(int emn = 0; emn < _EHRENFEST_COUNT_TCF_->nF*_EHRENFEST_COUNT_TCF_->nF; emn++) {
            _tmp_buffer[emn] = 0.0;
        }
        
        for(int em = 0; em < _EHRENFEST_COUNT_TCF_->nF; em++)
            for(int el = 0; el < _EHRENFEST_COUNT_TCF_->nF; el++)
                for(int ek = 0; ek < _EHRENFEST_COUNT_TCF_->nF; ek++)
                    _tmp_buffer[em*_EHRENFEST_COUNT_TCF_->nF+el] += 
                        _EHRENFEST_COUNT_DYNVAR_->locAdiaTransform[em*_EHRENFEST_COUNT_TCF_->nF+ek]
                        * _tmp_adiabatic_tcf[ek*_EHRENFEST_COUNT_TCF_->nF+el];

        for(int emn = 0; emn < _EHRENFEST_COUNT_TCF_->nF*_EHRENFEST_COUNT_TCF_->nF; emn++)
            _tmp_adiabatic_tcf[emn] = 0.0;

        for(int em = 0; em < _EHRENFEST_COUNT_TCF_->nF; em++)
            for(int en = 0; en < _EHRENFEST_COUNT_TCF_->nF; en++)
                for(int el = 0; el < _EHRENFEST_COUNT_TCF_->nF; el++)
                    _tmp_adiabatic_tcf[em*_EHRENFEST_COUNT_TCF_->nF+en] += 
                        _tmp_buffer[em*_EHRENFEST_COUNT_TCF_->nF+el]
                        * conj(_EHRENFEST_COUNT_DYNVAR_->locAdiaTransform[en*_EHRENFEST_COUNT_TCF_->nF+el]);

        for(int em = 0; em < _EHRENFEST_COUNT_TCF_->nF; em++) {
            for(int en = 0; en < _EHRENFEST_COUNT_TCF_->nF; en++) {
                tcf_result[2*(em*_EHRENFEST_COUNT_TCF_->nF+en)] = creal(_tmp_adiabatic_tcf[em*_EHRENFEST_COUNT_TCF_->nF+en]);
                tcf_result[2*(em*_EHRENFEST_COUNT_TCF_->nF+en)+1] = cimag(_tmp_adiabatic_tcf[em*_EHRENFEST_COUNT_TCF_->nF+en]);
            }
        }

    }

    _SAFE_FREE( _tmp_adiabatic_tcf);
    _SAFE_FREE( _tmp_buffer);
    return;
}

void device_ehrenfest_count_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {
    return;
}