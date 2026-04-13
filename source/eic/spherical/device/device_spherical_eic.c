/**
 * @file device_spherical_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the spherical electronic initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/eic/spherical_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _SPHERICAL_EIC_ ((struct spherical_eic*)eic)
#define _SPHERICAL_EIC_SRC_ ((struct spherical_eic*)eic_src)
#define _SPHERICAL_EIC_DST_ ((struct spherical_eic*)eic_dst)
#define _SPHERICAL_SETUP_ ((struct setup_definition*)setup)
#define _SPHERICAL_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_spherical_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_DEVICE_(eic,void,1,sizeof(struct spherical_eic));
    return eic;
}

void device_spherical_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    memcpy(eic_dst,eic_src,sizeof(struct spherical_eic));

    _SAFE_MALLOC_DEVICE_(_SPHERICAL_EIC_DST_->initialDensityMatrix,dcmplx,_SPHERICAL_EIC_DST_->nF*_SPHERICAL_EIC_DST_->nF,sizeof(dcmplx));
    memcpy(_SPHERICAL_EIC_DST_->initialDensityMatrix,_SPHERICAL_EIC_SRC_->initialDensityMatrix,_SPHERICAL_EIC_DST_->nF*_SPHERICAL_EIC_DST_->nF*sizeof(dcmplx));

    return;
}

void device_spherical_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_SPHERICAL_EIC_->initialDensityMatrix);
    free(_SPHERICAL_EIC_); eic = NULL;
    return;
}

void device_spherical_eic_initializer(
    void* eic,
    void* dynamical_variables
) {
    // ! Note that this is called iternatively in a single thread
    if(_SPHERICAL_DYNVAR_->locdiabElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_SPHERICAL_DYNVAR_->locdiabElectronicg,dcmplx,_SPHERICAL_EIC_->nF,sizeof(dcmplx)); }
    if(_SPHERICAL_DYNVAR_->locadiaElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_SPHERICAL_DYNVAR_->locadiaElectronicg,dcmplx,_SPHERICAL_EIC_->nF,sizeof(dcmplx)); }
    
    _SPHERICAL_DYNVAR_->locdiabElectronicCVg = NULL;
    _SPHERICAL_DYNVAR_->locadiaElectronicCVg = NULL;
    _SPHERICAL_DYNVAR_->locElectronicCVs = NULL;

    double _tempRadius = 0.0;
    dcmplx* _targetElectronicg = ((_SPHERICAL_EIC_->representation==_REPRESENTATION_DIABATIC)?(_SPHERICAL_DYNVAR_->locdiabElectronicg):(_SPHERICAL_DYNVAR_->locadiaElectronicg));
    for(int em = 0; em < _SPHERICAL_EIC_->nF; em++) {
        _targetElectronicg[em] = _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)+_DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)*I;
        _tempRadius += creal(_targetElectronicg[em])*creal(_targetElectronicg[em])+cimag(_targetElectronicg[em])*cimag(_targetElectronicg[em]);
    }
    _tempRadius = sqrt(2.0*(1.0+_SPHERICAL_EIC_->nF*_SPHERICAL_EIC_->gamma)) / sqrt(_tempRadius);
    for(int em = 0; em < _SPHERICAL_EIC_->nF; em++) {
        _targetElectronicg[em] *= _tempRadius;
    }

    dcmplx _tmpBuffer = 0.0;
    for(int em = 0; em < _SPHERICAL_EIC_->nF; em++) {
        for(int en = 0; en < _SPHERICAL_EIC_->nF; en++) {
            _tmpBuffer += _targetElectronicg[em]*conj(_targetElectronicg[en])*_SPHERICAL_EIC_->initialDensityMatrix[en*_SPHERICAL_EIC_->nF+em]/2.0;
        }
        _tmpBuffer -= _SPHERICAL_EIC_->initialDensityMatrix[em*_SPHERICAL_EIC_->nF+em]*_SPHERICAL_EIC_->gamma;
    }
    *(_SPHERICAL_DYNVAR_->loc_initial_condition_weight) = _tmpBuffer*_SPHERICAL_EIC_->nF;
    
    return;
}