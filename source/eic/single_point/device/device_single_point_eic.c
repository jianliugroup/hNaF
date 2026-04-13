/**
 * @file device_single_point_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the single_point electronic initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/eic/single_point_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _SINGLE_POINT_EIC_ ((struct single_point_eic*)eic)
#define _SINGLE_POINT_EIC_SRC_ ((struct single_point_eic*)eic_src)
#define _SINGLE_POINT_EIC_DST_ ((struct single_point_eic*)eic_dst)
#define _SINGLE_POINT_SETUP_ ((struct setup_definition*)setup)
#define _SINGLE_POINT_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_single_point_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_DEVICE_(eic,void,1,sizeof(struct single_point_eic));
    return eic;
}

void device_single_point_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    memcpy(eic_dst,eic_src,sizeof(struct single_point_eic));

    _SAFE_MALLOC_DEVICE_(_SINGLE_POINT_EIC_DST_->initialDensityMatrix,dcmplx,_SINGLE_POINT_EIC_DST_->nF*_SINGLE_POINT_EIC_DST_->nF,sizeof(dcmplx));
    memcpy(_SINGLE_POINT_EIC_DST_->initialDensityMatrix,_SINGLE_POINT_EIC_SRC_->initialDensityMatrix,_SINGLE_POINT_EIC_DST_->nF*_SINGLE_POINT_EIC_DST_->nF*sizeof(dcmplx));

    return;
}

void device_single_point_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_SINGLE_POINT_EIC_->initialDensityMatrix);
    free(_SINGLE_POINT_EIC_); eic = NULL;
    return;
}

void device_single_point_eic_initializer(
    void* eic,
    void* dynamical_variables
) {
    // ! Note that this is called iternatively in a single thread
    if(_SINGLE_POINT_DYNVAR_->locdiabElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_SINGLE_POINT_DYNVAR_->locdiabElectronicg,dcmplx,_SINGLE_POINT_EIC_->nF,sizeof(dcmplx)); }
    if(_SINGLE_POINT_DYNVAR_->locadiaElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_SINGLE_POINT_DYNVAR_->locadiaElectronicg,dcmplx,_SINGLE_POINT_EIC_->nF,sizeof(dcmplx)); }
    
    _SINGLE_POINT_DYNVAR_->locdiabElectronicCVg = NULL;
    _SINGLE_POINT_DYNVAR_->locadiaElectronicCVg = NULL;
    _SINGLE_POINT_DYNVAR_->locElectronicCVs = NULL;

    dcmplx* _targetElectronicg = ((_SINGLE_POINT_EIC_->representation==_REPRESENTATION_DIABATIC)?(_SINGLE_POINT_DYNVAR_->locdiabElectronicg):(_SINGLE_POINT_DYNVAR_->locadiaElectronicg));
    for(int em = 0; em < _SINGLE_POINT_DYNVAR_->nF; em++) {
        _targetElectronicg[em] = ((em==_SINGLE_POINT_EIC_->initialState)?sqrt(2.0):0.0);
    }

    *(_SINGLE_POINT_DYNVAR_->loc_initial_condition_weight) = 0.0;
    for(int _m = 0; _m < _SINGLE_POINT_EIC_->nF; _m++) {
        for(int _n = 0; _n < _SINGLE_POINT_EIC_->nF; _n++) {
           *(_SINGLE_POINT_DYNVAR_->loc_initial_condition_weight) += _targetElectronicg[_m]*conj(_targetElectronicg[_n])*_SINGLE_POINT_EIC_->initialDensityMatrix[_n*_SINGLE_POINT_EIC_->nF+_m]/2.0;
        }
    }

    return;
}