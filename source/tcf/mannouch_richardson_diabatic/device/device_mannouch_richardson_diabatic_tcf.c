/**
 * @file device_mannouch_richardson_diabatic_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the diabatic mannouch-richardson tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/mannouch_richardson_diabatic_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MANNOUCH_RICHARDSON_DIABATIC_TCF_ ((struct mannouch_richardson_diabatic_tcf*)tcf)
#define _MANNOUCH_RICHARDSON_DIABATIC_TCF_SRC_ ((struct mannouch_richardson_diabatic_tcf*)tcf_src)
#define _MANNOUCH_RICHARDSON_DIABATIC_TCF_DST_ ((struct mannouch_richardson_diabatic_tcf*)tcf_dst)
#define _MANNOUCH_RICHARDSON_DIABATIC_SETUP_ ((struct setup_definition*)setup)
#define _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_mannouch_richardson_diabatic_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct mannouch_richardson_diabatic_tcf));
    return tcf;
}

void device_mannouch_richardson_diabatic_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct mannouch_richardson_diabatic_tcf));
    _SAFE_MALLOC_DEVICE_(_MANNOUCH_RICHARDSON_DIABATIC_TCF_DST_->initialDensityMatrix,dcmplx,_MANNOUCH_RICHARDSON_DIABATIC_TCF_SRC_->nF*_MANNOUCH_RICHARDSON_DIABATIC_TCF_SRC_->nF,sizeof(dcmplx));
    memcpy(_MANNOUCH_RICHARDSON_DIABATIC_TCF_DST_->initialDensityMatrix,_MANNOUCH_RICHARDSON_DIABATIC_TCF_SRC_->initialDensityMatrix,_MANNOUCH_RICHARDSON_DIABATIC_TCF_SRC_->nF*_MANNOUCH_RICHARDSON_DIABATIC_TCF_SRC_->nF*sizeof(dcmplx));
    return;
}

void device_mannouch_richardson_diabatic_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix); _MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix = NULL;
    free(_MANNOUCH_RICHARDSON_DIABATIC_TCF_); tcf = NULL;
    return;
}

void device_mannouch_richardson_diabatic_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    // ! The Mannouch-Richardson's TCF is defined by <G_{mn}(Ge) P_{mn}(Ge(t))>.
    // ! The G is calculated in the initializer, namely, loc_auxiliary_initial_condition_weight.
    // ! NOTE THAT this TCF is always defined under the ADIABATIC representation.
    dcmplx* targetElectronicg = _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->locdiabElectronicg;
    dcmplx tmp_result;

    // ! Diagonal term
    if(cabs(targetElectronicg[0]) > cabs(targetElectronicg[1])) {
        // ! Diagonal term: Theta 1
        tmp_result = 1.0 * _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[0];
        tcf_result[0] = creal(tmp_result);
        tcf_result[1] = cimag(tmp_result);
        tmp_result = 0.0;
        tcf_result[6] = creal(tmp_result);
        tcf_result[7] = cimag(tmp_result);
    } else {
        // ! Diagonal term: Theta 2
        tmp_result = 0.0;
        tcf_result[0] = creal(tmp_result);
        tcf_result[1] = cimag(tmp_result);
        tmp_result = 1.0 * _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[3];
        tcf_result[6] = creal(tmp_result);
        tcf_result[7] = cimag(tmp_result);
    }
    
    // ! Off-diagonal term
    tmp_result = 0.5*(targetElectronicg[0]*conj(targetElectronicg[1])) * _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[1];
    tcf_result[2] = creal(tmp_result);
    tcf_result[3] = cimag(tmp_result);
    tmp_result = conj(tmp_result);
    tcf_result[4] = creal(tmp_result);
    tcf_result[5] = cimag(tmp_result);

    return;
}

void device_mannouch_richardson_diabatic_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {

    // ! If the auxiliary initial condition weight is not allocated, we allocate the memory (and it will be freed by the deallocator of the dynamical variables)
    if(_MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight == NULL) {
        _SAFE_MALLOC_DEVICE_(_MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight,dcmplx,_MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->nF*_MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->nF, sizeof(dcmplx));
    }

    // ! We calculate the initial weight...
    // ! The Mannouch-Richardson's TCF is defined by
    // ! C_{\rho P_{mn}} = < G_{mn} (Ge) P_{mn} (Ge(t)) > where Ge serves as the phase space variables.
    // ! The initial weight G_{mn} (Ge) is defined by...
    // ! G_{mn}(Ge) = \rho_{kl} (Ge) G_{mn,kl} (Ge) 2
    // ! NOTE THAT This TCF is always defined under the ADIABATIC representation.
    dcmplx* targetElectronicg = _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->locdiabElectronicg;
    dcmplx* locAdiaDensityMatrix;   // This is the diabatic density matrix
    _SAFE_MALLOC_DEVICE_(locAdiaDensityMatrix, dcmplx, 4, sizeof(dcmplx));
    for(int i = 0; i < 4; i++)
        locAdiaDensityMatrix[i] = _MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix[i];
   
    // ! The \rho_{kl} (Ge) is defined to be..
    // ! Diagonal term: \theta(|g_1|^2-|g_2|^2) for k = l = 1 and \theta(|g_2|^2-|g_1|^2) for k = l = 2
    // ! Off_diagonal term: Meyer_miller
    dcmplx* _tmpRhoMapping;
    _SAFE_MALLOC_DEVICE_(_tmpRhoMapping,dcmplx,_MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->nF*_MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->nF,sizeof(dcmplx));
    if(cabs(targetElectronicg[0]) > cabs(targetElectronicg[1])) {
        // ! Diagonal term: Theta 1
        _tmpRhoMapping[0] = 1.0*locAdiaDensityMatrix[0];
        _tmpRhoMapping[3] = 0.0;
    } else {
        // ! Diagonal term: Theta 2
        _tmpRhoMapping[0] = 0.0;
        _tmpRhoMapping[3] = 1.0*locAdiaDensityMatrix[3];
    }
    // ! Off-diagonal term
    _tmpRhoMapping[1] = 0.5*(targetElectronicg[0]*conj(targetElectronicg[1]))*locAdiaDensityMatrix[1];
    _tmpRhoMapping[2] = conj(_tmpRhoMapping[1]);

    // ! We then calculate G_{mn} (Ge)...
    double _tmpAbs2Sz = cabs(
        targetElectronicg[0]*conj(targetElectronicg[0]) - targetElectronicg[1]*conj(targetElectronicg[1])
    );

    // ! Finally we calculate the auxiliary initial condition weight...
    for(int emn = 0; emn < 4; emn++)
        _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[emn] = 0.0;
    for(int emn = 0; emn < 4; emn++) {
        for(int ekl = 0; ekl < 4; ekl++) {
            if(
                ((emn == 0) || (emn == 3)) && ((ekl == 0) || (ekl == 3))
            ) {
                // ! P-P, W_{mnkl} = 2|S_Z| = _tmpAbs2Sz
                _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[emn] += _tmpRhoMapping[ekl]*_tmpAbs2Sz;
            } else if (
                ((emn == 0) || (emn == 3)) || ((ekl == 0) || (ekl == 3))
            ) {
                // ! P-C or C-P, W_{mnkl} = 2.0
                _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[emn] += _tmpRhoMapping[ekl]*2.0;
            } else {
                // ! C-C, W_{mnkl} = 3.0
                _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[emn] += _tmpRhoMapping[ekl]*3.0;
            }
        }
    }
    for(int emn = 0; emn < 4; emn++)
        _MANNOUCH_RICHARDSON_DIABATIC_DYNVAR_->loc_auxiliary_initial_condition_weight[emn] *= 2.0;

    // ! And delete the buffer...
    _SAFE_FREE(_tmpRhoMapping);
    _SAFE_FREE(locAdiaDensityMatrix);

    return;

}