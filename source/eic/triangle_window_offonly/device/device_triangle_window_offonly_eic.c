/**
 * @file device_triangle_window_offonly_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the triangle_window_offonly electronic initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_SUNWAY__
#include <athread.h>
#include <slave.h>
#endif // __CC_SUNWAY__

#include "../../../../include/eic/triangle_window_offonly_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _MARK_DCMPLX_DEFINED
#define _MARK_DCMPLX_DEFINED
typedef double complex dcmplx;
#endif // _MARK_DCMPLX_DEFINED

#define _TRIANGLE_WINDOW_OFFONLY_EIC_ ((struct triangle_window_offonly_eic*)eic)
#define _TRIANGLE_WINDOW_OFFONLY_EIC_SRC_ ((struct triangle_window_offonly_eic*)eic_src)
#define _TRIANGLE_WINDOW_OFFONLY_EIC_DST_ ((struct triangle_window_offonly_eic*)eic_dst)
#define _TRIANGLE_WINDOW_OFFONLY_SETUP_ ((struct setup_definition*)setup)
#define _TRIANGLE_WINDOW_OFFONLY_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_triangle_window_offonly_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_DEVICE_(eic,void,1,sizeof(struct triangle_window_offonly_eic));
    return eic;
}

void device_triangle_window_offonly_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    memcpy(eic_dst,eic_src,sizeof(struct triangle_window_offonly_eic));

    _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_OFFONLY_EIC_DST_->initialDensityMatrix,dcmplx,_TRIANGLE_WINDOW_OFFONLY_EIC_DST_->nF*_TRIANGLE_WINDOW_OFFONLY_EIC_DST_->nF,sizeof(dcmplx));
    memcpy(_TRIANGLE_WINDOW_OFFONLY_EIC_DST_->initialDensityMatrix,_TRIANGLE_WINDOW_OFFONLY_EIC_SRC_->initialDensityMatrix,_TRIANGLE_WINDOW_OFFONLY_EIC_DST_->nF*_TRIANGLE_WINDOW_OFFONLY_EIC_DST_->nF*sizeof(dcmplx));

    return;
}

void device_triangle_window_offonly_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_TRIANGLE_WINDOW_OFFONLY_EIC_->initialDensityMatrix);
    free(_TRIANGLE_WINDOW_OFFONLY_EIC_); eic = NULL;
    return;
}

void device_triangle_window_offonly_eic_initializer(
    void* eic,
    void* dynamical_variables
) {
    // ! Note that this is called iternatively in a single thread
    if(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locdiabElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locdiabElectronicg,dcmplx,_TRIANGLE_WINDOW_OFFONLY_EIC_->nF,sizeof(dcmplx)); }
    if(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locadiaElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locadiaElectronicg,dcmplx,_TRIANGLE_WINDOW_OFFONLY_EIC_->nF,sizeof(dcmplx)); }
    
    if(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locdiabElectronicCVg == NULL) { _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locdiabElectronicCVg,dcmplx,_TRIANGLE_WINDOW_OFFONLY_EIC_->nF*_TRIANGLE_WINDOW_OFFONLY_EIC_->nF,sizeof(dcmplx)); }
    if(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locadiaElectronicCVg == NULL) { _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locadiaElectronicCVg,dcmplx,_TRIANGLE_WINDOW_OFFONLY_EIC_->nF*_TRIANGLE_WINDOW_OFFONLY_EIC_->nF,sizeof(dcmplx)); }
    if(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locElectronicCVs == NULL) { _SAFE_MALLOC_DEVICE_(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locElectronicCVs,double,_TRIANGLE_WINDOW_OFFONLY_EIC_->nF,sizeof(double)); }

    int locinitialState = _TRIANGLE_WINDOW_OFFONLY_EIC_->initialState;
    if(locinitialState == -1) {
        locinitialState = (int)(_DEVICE_MINSTD_RAND0_genrand32_real1()*_TRIANGLE_WINDOW_OFFONLY_EIC_->nF);
    }

    double _tempzeta1, _tempzeta2, _tempaction, _tempphase;
    dcmplx* _targetElectronicg = ((_TRIANGLE_WINDOW_OFFONLY_EIC_->representation==_REPRESENTATION_DIABATIC)?(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locdiabElectronicg):(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locadiaElectronicg));
    dcmplx* _targetElectronicCVg = ((_TRIANGLE_WINDOW_OFFONLY_EIC_->representation==_REPRESENTATION_DIABATIC)?(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locdiabElectronicCVg):(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locadiaElectronicCVg));
    while(1) {
        _tempzeta1 = _DEVICE_MINSTD_RAND0_genrand32_real1();
        _tempzeta2 = _DEVICE_MINSTD_RAND0_genrand32_real1();
        if(_tempzeta1+_tempzeta2 < 1.0) { break; }
    }
    for(int em = 0; em < _TRIANGLE_WINDOW_OFFONLY_DYNVAR_->nF; em++) {
        if(em != locinitialState) {
            _tempaction = (1.0-_tempzeta1)*_DEVICE_MINSTD_RAND0_genrand32_real1();
        } else {
            _tempaction = 1.0 + _tempzeta1;
        }
        _tempphase = 2.0*_PI*_DEVICE_MINSTD_RAND0_genrand32_real2();
        _targetElectronicg[em] = sqrt(2.0*_tempaction)*cexp(I*_tempphase);
    }

    *(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->loc_initial_condition_weight) = 0.0;
    for(int _m = 0; _m < _TRIANGLE_WINDOW_OFFONLY_EIC_->nF; _m++) {
        for(int _n = 0; _n < _TRIANGLE_WINDOW_OFFONLY_EIC_->nF; _n++) {
           *(_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->loc_initial_condition_weight) += _targetElectronicg[_m]*conj(_targetElectronicg[_n])*_TRIANGLE_WINDOW_OFFONLY_EIC_->initialDensityMatrix[_n*_TRIANGLE_WINDOW_OFFONLY_EIC_->nF+_m]/2.0;
        }
    }

    // cv initial condition
    for(int ek = 0; ek < _TRIANGLE_WINDOW_OFFONLY_DYNVAR_->nF; ek++) {
        // prepare electronicCVs. NOTE THAT norm returns "2-norm^2" in mathematics.
        // id est, something like gxlist^2+gplist^2.
        if((ek == locinitialState) && (0.5*pow(cabs(_targetElectronicg[ek]),2.0) < 1.0)) {
            _TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locElectronicCVs[ek] = -1.0;
        } else {
            _TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locElectronicCVs[ek] = 1.0;
        }
        
        // prepare CV coordinates
        for(int en = 0; en < _TRIANGLE_WINDOW_OFFONLY_DYNVAR_->nF; en++) {
            if(en == ek) {
                double _tempCVRadius = 0.5*pow(cabs(_targetElectronicg[ek]),2.0); // NOTE THAT norm returns "2-norm^2" in mathematics.
                if(en == locinitialState)
                    _tempCVRadius -= 1.0;
                _tempCVRadius *= 2.0 / _TRIANGLE_WINDOW_OFFONLY_DYNVAR_->locElectronicCVs[ek];
                _tempCVRadius = sqrt(_tempCVRadius);

                double _tempCVGenRadius = 0.0;
                _targetElectronicCVg[ek*_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->nF+en] = _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)+_DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG)*I;
                _tempCVGenRadius = cabs(_targetElectronicCVg[ek*_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->nF+en]); // NOTE THAT norm returns "2-norm^2" in mathematics.
                _targetElectronicCVg[ek*_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->nF+en] *= _tempCVRadius / _tempCVGenRadius;

            } else {
                _targetElectronicCVg[ek*_TRIANGLE_WINDOW_OFFONLY_DYNVAR_->nF+en] = 0.0;
            }
        }
    }

    return;
}