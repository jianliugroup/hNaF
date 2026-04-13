/**
 * @file device_uniform_domination_rescaled_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the uniform_domination_rescaled electronic initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/eic/uniform_domination_rescaled_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _UNIFORM_DOMINATION_RESCALED_EIC_ ((struct uniform_domination_rescaled_eic*)eic)
#define _UNIFORM_DOMINATION_RESCALED_EIC_SRC_ ((struct uniform_domination_rescaled_eic*)eic_src)
#define _UNIFORM_DOMINATION_RESCALED_EIC_DST_ ((struct uniform_domination_rescaled_eic*)eic_dst)
#define _UNIFORM_DOMINATION_RESCALED_SETUP_ ((struct setup_definition*)setup)
#define _UNIFORM_DOMINATION_RESCALED_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_uniform_domination_rescaled_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_DEVICE_(eic,void,1,sizeof(struct uniform_domination_rescaled_eic));
    return eic;
}

void device_uniform_domination_rescaled_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    memcpy(eic_dst,eic_src,sizeof(struct uniform_domination_rescaled_eic));

    _SAFE_MALLOC_DEVICE_(_UNIFORM_DOMINATION_RESCALED_EIC_DST_->initialDensityMatrix,dcmplx,_UNIFORM_DOMINATION_RESCALED_EIC_DST_->nF*_UNIFORM_DOMINATION_RESCALED_EIC_DST_->nF,sizeof(dcmplx));
    memcpy(_UNIFORM_DOMINATION_RESCALED_EIC_DST_->initialDensityMatrix,_UNIFORM_DOMINATION_RESCALED_EIC_SRC_->initialDensityMatrix,_UNIFORM_DOMINATION_RESCALED_EIC_DST_->nF*_UNIFORM_DOMINATION_RESCALED_EIC_DST_->nF*sizeof(dcmplx));

    return;
}

void device_uniform_domination_rescaled_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix);
    free(_UNIFORM_DOMINATION_RESCALED_EIC_); eic = NULL;
    return;
}

void device_uniform_domination_rescaled_eic_initializer(
    void* eic,
    void* dynamical_variables
) {
    // ! Note that this is called iternatively in a single thread
    if(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locdiabElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locdiabElectronicg,dcmplx,_UNIFORM_DOMINATION_RESCALED_EIC_->nF,sizeof(dcmplx)); }
    if(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locadiaElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locadiaElectronicg,dcmplx,_UNIFORM_DOMINATION_RESCALED_EIC_->nF,sizeof(dcmplx)); }
    
    if(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locdiabElectronicCVg == NULL) { _SAFE_MALLOC_DEVICE_(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locdiabElectronicCVg,dcmplx,_UNIFORM_DOMINATION_RESCALED_EIC_->nF*_UNIFORM_DOMINATION_RESCALED_EIC_->nF,sizeof(dcmplx)); }
    if(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locadiaElectronicCVg == NULL) { _SAFE_MALLOC_DEVICE_(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locadiaElectronicCVg,dcmplx,_UNIFORM_DOMINATION_RESCALED_EIC_->nF*_UNIFORM_DOMINATION_RESCALED_EIC_->nF,sizeof(dcmplx)); }
    if(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locElectronicCVs == NULL) { _SAFE_MALLOC_DEVICE_(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locElectronicCVs,double,_UNIFORM_DOMINATION_RESCALED_EIC_->nF,sizeof(double)); }

    double _tempRadius = 0.0, _maxBuffer = 0.0, _currRadius2Record;
    int _maxIndex = 0;
    dcmplx _swapBuffer;
    dcmplx* _targetElectronicg = ((_UNIFORM_DOMINATION_RESCALED_EIC_->representation==_REPRESENTATION_DIABATIC)?(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locdiabElectronicg):(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locadiaElectronicg));
    dcmplx* _targetElectronicCVg = ((_UNIFORM_DOMINATION_RESCALED_EIC_->representation==_REPRESENTATION_DIABATIC)?(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locdiabElectronicCVg):(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->locadiaElectronicCVg));
    
    for(int em = 0; em < _UNIFORM_DOMINATION_RESCALED_EIC_->nF; em++) {
        _targetElectronicg[em] = _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)+_DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)*I;
        _currRadius2Record = creal(_targetElectronicg[em])*creal(_targetElectronicg[em])+cimag(_targetElectronicg[em])*cimag(_targetElectronicg[em]);
        _tempRadius += _currRadius2Record;
        if(_currRadius2Record > _maxBuffer) {
            _maxBuffer = _currRadius2Record;
            _maxIndex = em;
        }
    }
    _swapBuffer = _targetElectronicg[_maxIndex];
    _targetElectronicg[_maxIndex] = _targetElectronicg[_UNIFORM_DOMINATION_RESCALED_EIC_->initialState];
    _targetElectronicg[_UNIFORM_DOMINATION_RESCALED_EIC_->initialState] = _swapBuffer;
    
    _tempRadius = sqrt(2.0*(1.0+_UNIFORM_DOMINATION_RESCALED_EIC_->nF*_UNIFORM_DOMINATION_RESCALED_EIC_->gamma)) / sqrt(_tempRadius);
    for(int em = 0; em < _UNIFORM_DOMINATION_RESCALED_EIC_->nF; em++) {
        _targetElectronicg[em] *= _tempRadius;
    }

    dcmplx _tmpBuffer = 0.0;
    // ! calculate the off-diagonal terms
    for(int em = 0; em < _UNIFORM_DOMINATION_RESCALED_EIC_->nF; em++) {
        for(int en = 0; en < _UNIFORM_DOMINATION_RESCALED_EIC_->nF; en++) {
            if(em != en)
                _tmpBuffer += _targetElectronicg[em]*conj(_targetElectronicg[en])*_UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix[en*_UNIFORM_DOMINATION_RESCALED_EIC_->nF+em]*(1.0+_UNIFORM_DOMINATION_RESCALED_EIC_->nF)/2.0;
        }
    }
    // ! calculate the diagonal terms
    _maxBuffer = 0.0; _maxIndex = 0;
    for(int em = 0; em < _UNIFORM_DOMINATION_RESCALED_EIC_->nF; em++) {
        _currRadius2Record = creal(_targetElectronicg[em])*creal(_targetElectronicg[em])+cimag(_targetElectronicg[em])*cimag(_targetElectronicg[em]);\
        if(_currRadius2Record > _maxBuffer) {
            _maxBuffer = _currRadius2Record;
            _maxIndex = em;
        }
    }
    _tmpBuffer += _UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix[_maxIndex*_UNIFORM_DOMINATION_RESCALED_EIC_->nF+_maxIndex];
    
    // ! Note that in the CMM formulation the _uniform_domination_rescaled_dynvar_ ~~ should be multiplied by a phase space volume nF. ~~ should NOT be multiplied by nF.
    *(_UNIFORM_DOMINATION_RESCALED_DYNVAR_->loc_initial_condition_weight) = _tmpBuffer; // not *_UNIFORM_DOMINATION_RESCALED_EIC_->nF;
    
    // cv initial condition
    for(int ek = 0; ek < _UNIFORM_DOMINATION_RESCALED_DYNVAR_->nF; ek++) {
        // prepare electronicCVs. NOTE THAT norm returns "2-norm^2" in mathematics.
        // id est, something like gxlist^2+gplist^2.
        if((ek == _UNIFORM_DOMINATION_RESCALED_EIC_->initialState) && (0.5*pow(cabs(_targetElectronicg[ek]),2.0) < 1.0)) {
            _UNIFORM_DOMINATION_RESCALED_DYNVAR_->locElectronicCVs[ek] = -1.0;
        } else {
            _UNIFORM_DOMINATION_RESCALED_DYNVAR_->locElectronicCVs[ek] = 1.0;
        }
        
        // prepare CV coordinates
        for(int en = 0; en < _UNIFORM_DOMINATION_RESCALED_DYNVAR_->nF; en++) {
            if(en == ek) {
                double _tempCVRadius = 0.5*pow(cabs(_targetElectronicg[ek]),2.0); // NOTE THAT norm returns "2-norm^2" in mathematics.
                if(en == _UNIFORM_DOMINATION_RESCALED_EIC_->initialState)
                    _tempCVRadius -= 1.0;
                _tempCVRadius *= 2.0 / _UNIFORM_DOMINATION_RESCALED_DYNVAR_->locElectronicCVs[ek];
                _tempCVRadius = sqrt(_tempCVRadius);

                double _tempCVGenRadius = 0.0;
                _targetElectronicCVg[ek*_UNIFORM_DOMINATION_RESCALED_DYNVAR_->nF+en] = _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)+_DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)*I;
                _tempCVGenRadius = cabs(_targetElectronicCVg[ek*_UNIFORM_DOMINATION_RESCALED_DYNVAR_->nF+en]); // NOTE THAT norm returns "2-norm^2" in mathematics.
                _targetElectronicCVg[ek*_UNIFORM_DOMINATION_RESCALED_DYNVAR_->nF+en] *= _tempCVRadius / _tempCVGenRadius;

            } else {
                _targetElectronicCVg[ek*_UNIFORM_DOMINATION_RESCALED_DYNVAR_->nF+en] = 0.0;
            }
        }
    }
    
    return;
}