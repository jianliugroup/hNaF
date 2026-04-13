/**
 * @file device_from_file_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the from_file electronic initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/eic/from_file_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _FROM_FILE_EIC_ ((struct from_file_eic*)eic)
#define _FROM_FILE_EIC_SRC_ ((struct from_file_eic*)eic_src)
#define _FROM_FILE_EIC_DST_ ((struct from_file_eic*)eic_dst)
#define _FROM_FILE_SETUP_ ((struct setup_definition*)setup)
#define _FROM_FILE_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_from_file_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_DEVICE_(eic,void,1,sizeof(struct from_file_eic));
    return eic;
}

void device_from_file_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    memcpy(eic_dst,eic_src,sizeof(struct from_file_eic));

    _SAFE_MALLOC_DEVICE_(
        _FROM_FILE_EIC_DST_->icList,
        double,
        _FROM_FILE_EIC_DST_->ndph
            * _FROM_FILE_EIC_DST_->nicpb
            * 2
            * _FROM_FILE_EIC_DST_->nF,
        sizeof(double)
    );
    memcpy(
        _FROM_FILE_EIC_DST_->icList,
        _FROM_FILE_EIC_SRC_->icList,
        _FROM_FILE_EIC_DST_->ndph
            * _FROM_FILE_EIC_DST_->nicpb
            * 2
            * _FROM_FILE_EIC_DST_->nF
        * sizeof(double)
    );

    _SAFE_MALLOC_DEVICE_(
        _FROM_FILE_EIC_DST_->initialDensityMatrix,
        dcmplx,
        _FROM_FILE_EIC_DST_->nF*_FROM_FILE_EIC_DST_->nF,
        sizeof(dcmplx)
    );
    memcpy(
        _FROM_FILE_EIC_DST_->initialDensityMatrix,
        _FROM_FILE_EIC_SRC_->initialDensityMatrix,
        _FROM_FILE_EIC_DST_->nF*_FROM_FILE_EIC_DST_->nF
        * sizeof(dcmplx)
    );

    return;

}

void device_from_file_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_FROM_FILE_EIC_->icList);
    _SAFE_FREE(_FROM_FILE_EIC_->initialDensityMatrix);
    free(_FROM_FILE_EIC_); eic = NULL;
    return;
}

void device_from_file_eic_initializer(
    void* eic,
    void* dynamical_variables
) {
    // ! Note that this is called iternatively in a single thread
    if(_FROM_FILE_DYNVAR_->locdiabElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_FROM_FILE_DYNVAR_->locdiabElectronicg,dcmplx,_FROM_FILE_EIC_->nF,sizeof(dcmplx)); }
    if(_FROM_FILE_DYNVAR_->locadiaElectronicg == NULL) { _SAFE_MALLOC_DEVICE_(_FROM_FILE_DYNVAR_->locadiaElectronicg,dcmplx,_FROM_FILE_EIC_->nF,sizeof(dcmplx)); }
    
    _FROM_FILE_DYNVAR_->locdiabElectronicCVg = NULL;
    _FROM_FILE_DYNVAR_->locadiaElectronicCVg = NULL;
    _FROM_FILE_DYNVAR_->locElectronicCVs = NULL;

    dcmplx* _targetElectronicg = ((_FROM_FILE_EIC_->representation==_REPRESENTATION_DIABATIC)?(_FROM_FILE_DYNVAR_->locdiabElectronicg):(_FROM_FILE_DYNVAR_->locadiaElectronicg));
    
    for(int em = 0; em < _FROM_FILE_EIC_->nF; em++) {
        _targetElectronicg[em] = _FROM_FILE_EIC_->icList[
            _FROM_FILE_DYNVAR_->deviceIndex
                * _FROM_FILE_EIC_->nicpb
                * 2
                * _FROM_FILE_EIC_->nF
            + _FROM_FILE_DYNVAR_->icIndex
                * 2
                * _FROM_FILE_EIC_->nF
            + em * 2
        ] + I * _FROM_FILE_EIC_->icList[
            _FROM_FILE_DYNVAR_->deviceIndex
                * _FROM_FILE_EIC_->nicpb
                * 2
                * _FROM_FILE_EIC_->nF
            + _FROM_FILE_DYNVAR_->icIndex
                * 2
                * _FROM_FILE_EIC_->nF
            + em * 2 + 1
        ];
    }

    *(_FROM_FILE_DYNVAR_->loc_initial_condition_weight) = 0.0;
    for(int _m = 0; _m < _FROM_FILE_EIC_->nF; _m++) {
        for(int _n = 0; _n < _FROM_FILE_EIC_->nF; _n++) {
           *(_FROM_FILE_DYNVAR_->loc_initial_condition_weight) += _targetElectronicg[_m]*conj(_targetElectronicg[_n])*_FROM_FILE_EIC_->initialDensityMatrix[_n*_FROM_FILE_EIC_->nF+_m]/2.0;
        }
    }

    return;
    
}