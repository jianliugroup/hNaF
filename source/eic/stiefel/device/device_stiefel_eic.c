/**
 * @file device_stiefel_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the stiefel manifold electronic initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/eic/stiefel_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _STIEFEL_EIC_ ((struct stiefel_eic*)eic)
#define _STIEFEL_EIC_SRC_ ((struct stiefel_eic*)eic_src)
#define _STIEFEL_EIC_DST_ ((struct stiefel_eic*)eic_dst)
#define _STIEFEL_SETUP_ ((struct setup_definition*)setup)
#define _STIEFEL_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_stiefel_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_DEVICE_(eic,void,1,sizeof(struct stiefel_eic));
    return eic;
}

void device_stiefel_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    memcpy(eic_dst,eic_src,sizeof(struct stiefel_eic));

    _SAFE_MALLOC_DEVICE_(_STIEFEL_EIC_DST_->initialDensityMatrix,dcmplx,_STIEFEL_EIC_DST_->nF*_STIEFEL_EIC_DST_->nF,sizeof(dcmplx));
    memcpy(_STIEFEL_EIC_DST_->initialDensityMatrix,_STIEFEL_EIC_SRC_->initialDensityMatrix,_STIEFEL_EIC_DST_->nF*_STIEFEL_EIC_DST_->nF*sizeof(dcmplx));

    return;
}

void device_stiefel_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_STIEFEL_EIC_->initialDensityMatrix);
    free(_STIEFEL_EIC_); eic = NULL;
    return;
}

void device_stiefel_eic_initializer(
    void* eic,
    void* dynamical_variables
) {
    // ! Note that this is called iternatively in a single thread
    if(_STIEFEL_DYNVAR_->locdiabElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_STIEFEL_DYNVAR_->locdiabElectronicg,dcmplx,_STIEFEL_EIC_->nF,sizeof(dcmplx)); }
    if(_STIEFEL_DYNVAR_->locadiaElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_STIEFEL_DYNVAR_->locadiaElectronicg,dcmplx,_STIEFEL_EIC_->nF,sizeof(dcmplx)); }
    
    if(_STIEFEL_DYNVAR_->locdiabElectronicCVg == NULL) { _SAFE_MALLOC_DEVICE_(_STIEFEL_DYNVAR_->locdiabElectronicCVg,dcmplx,_STIEFEL_EIC_->nF*_STIEFEL_EIC_->nF,sizeof(dcmplx)); }
    if(_STIEFEL_DYNVAR_->locadiaElectronicCVg == NULL) { _SAFE_MALLOC_DEVICE_(_STIEFEL_DYNVAR_->locadiaElectronicCVg,dcmplx,_STIEFEL_EIC_->nF*_STIEFEL_EIC_->nF,sizeof(dcmplx)); }
    if(_STIEFEL_DYNVAR_->locElectronicCVs == NULL) { _SAFE_MALLOC_DEVICE_(_STIEFEL_DYNVAR_->locElectronicCVs,double,_STIEFEL_EIC_->nF,sizeof(double)); }

    double _tempRadius = 0.0;
    dcmplx* _targetElectronicg = ((_STIEFEL_EIC_->representation==_REPRESENTATION_DIABATIC)?(_STIEFEL_DYNVAR_->locdiabElectronicg):(_STIEFEL_DYNVAR_->locadiaElectronicg));
    dcmplx* _targetElectronicCVg = ((_STIEFEL_EIC_->representation==_REPRESENTATION_DIABATIC)?(_STIEFEL_DYNVAR_->locdiabElectronicCVg):(_STIEFEL_DYNVAR_->locadiaElectronicCVg));

    for(int em = 0; em < _STIEFEL_EIC_->nF; em++) {
        _targetElectronicg[em] = _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)+_DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)*I;
        _tempRadius += creal(_targetElectronicg[em])*creal(_targetElectronicg[em])+cimag(_targetElectronicg[em])*cimag(_targetElectronicg[em]);
    }
    _tempRadius = sqrt(2.0*(1.0+_STIEFEL_EIC_->nF*_STIEFEL_EIC_->gamma)) / sqrt(_tempRadius);
    for(int em = 0; em < _STIEFEL_EIC_->nF; em++) {
        _targetElectronicg[em] *= _tempRadius;
    }

    dcmplx _tmpBuffer = 0.0;
    for(int em = 0; em < _STIEFEL_EIC_->nF; em++) {
        for(int en = 0; en < _STIEFEL_EIC_->nF; en++) {
            _tmpBuffer += _targetElectronicg[em]*conj(_targetElectronicg[en])*_STIEFEL_EIC_->initialDensityMatrix[en*_STIEFEL_EIC_->nF+em]/2.0;
        }
        _tmpBuffer -= _STIEFEL_EIC_->initialDensityMatrix[em*_STIEFEL_EIC_->nF+em]*_STIEFEL_EIC_->gamma;
    }
    *(_STIEFEL_DYNVAR_->loc_initial_condition_weight) = _tmpBuffer*_STIEFEL_EIC_->nF;
    

    // cv initial condition
    for(int ek = 0; ek < _STIEFEL_DYNVAR_->nF; ek++) {
        // prepare electronicCVs. NOTE THAT norm returns "2-norm^2" in mathematics.
        // id est, something like gxlist^2+gplist^2.
        if((ek == _STIEFEL_EIC_->initialState) && (0.5*pow(cabs(_targetElectronicg[ek]),2.0) < 1.0)) {
            _STIEFEL_DYNVAR_->locElectronicCVs[ek] = -1.0;
        } else {
            _STIEFEL_DYNVAR_->locElectronicCVs[ek] = 1.0;
        }
        
        // prepare CV coordinates
        for(int en = 0; en < _STIEFEL_DYNVAR_->nF; en++) {
            if(en == ek) {
                double _tempCVRadius = 0.5*pow(cabs(_targetElectronicg[ek]),2.0); // NOTE THAT norm returns "2-norm^2" in mathematics.
                if(en == _STIEFEL_EIC_->initialState)
                    _tempCVRadius -= 1.0;
                _tempCVRadius *= 2.0 / _STIEFEL_DYNVAR_->locElectronicCVs[ek];
                _tempCVRadius = sqrt(_tempCVRadius);

                double _tempCVGenRadius = 0.0;
                _targetElectronicCVg[ek*_STIEFEL_DYNVAR_->nF+en] = _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)+_DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)*I;
                _tempCVGenRadius = cabs(_targetElectronicCVg[ek*_STIEFEL_DYNVAR_->nF+en]); // NOTE THAT norm returns "2-norm^2" in mathematics.
                _targetElectronicCVg[ek*_STIEFEL_DYNVAR_->nF+en] *= _tempCVRadius / _tempCVGenRadius;

            } else {
                _targetElectronicCVg[ek*_STIEFEL_DYNVAR_->nF+en] = 0.0;
            }
        }
    }
    
    return;

}