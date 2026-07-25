/**
 * @file device_hill_window_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the hill-window tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/hill_window_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _HILL_WINDOW_TCF_ ((struct hill_window_tcf*)tcf)
#define _HILL_WINDOW_TCF_SRC_ ((struct hill_window_tcf*)tcf_src)
#define _HILL_WINDOW_TCF_DST_ ((struct hill_window_tcf*)tcf_dst)
#define _HILL_WINDOW_SETUP_ ((struct setup_definition*)setup)
#define _HILL_WINDOW_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_hill_window_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct hill_window_tcf));
    return tcf;
}

void device_hill_window_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct hill_window_tcf));
    return;
}

void device_hill_window_tcf_deallocator(
    void* tcf
) {
    free(_HILL_WINDOW_TCF_); tcf = NULL;
    return;
}

void device_hill_window_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {

    // ! The Hill Window TCF is defined by the follow formula...
    // ! Diagonal Term
    // !    K_{ii}^{-1} = N^{-1} THETA_i (Prod_{j \neq i} (e^{(i)}-e^{(j)}))^{B(F)}
    // !    B(F) = 3/7(F-1) + 60/7(F+13)
    // !    e^{(i)} = |c_i|^2
    // ! Off-diagonal Term
    // !    This is the conventional CMM, id est, c_i^*c_j.
    // ! Note that an extra normalization factor is required, i.e., Tr[IK^{-1}] = \sum_{n} K^{-1}_{nn}
    
    double _tmpB = (
        3.0/7.0/(-1.0+_HILL_WINDOW_TCF_->nF)+60.0/7.0/(_HILL_WINDOW_TCF_->nF+13.0)
    );  // ! The B(F) term,
    double _tmpNormalization = 0.0;
    double _tmpVectorNormalizationFactor = 0.0;
    double _tmpProd;
    dcmplx* targetElectronicg = ((_HILL_WINDOW_TCF_->representation==_REPRESENTATION_DIABATIC)?(_HILL_WINDOW_DYNVAR_->locdiabElectronicg):(_HILL_WINDOW_DYNVAR_->locadiaElectronicg));
    dcmplx tmp_result;
    double _tmpCurrPopulation = 0.0, _tmpMaxPopulation = 0.0;
    int _tmpMaxIndex = 0;
    double gammaD = 0.0;

    // ! gamma_{TCF} = F^{-1} (F-H(F))/(H(F)-1), where H(F) is the harmonic number \sum_{n=1}^{F} 1/n
    for(int em = 0; em < _HILL_WINDOW_TCF_->nF; em++) {
        gammaD += 1.0/(1.0+em);
    }   // ! here gamma is the harmonic number, and the gamma in the following is the exact gamma.
    gammaD = 1.0/_HILL_WINDOW_TCF_->nF * (_HILL_WINDOW_TCF_->nF - gammaD) / (gammaD - 1.0);

    // ! Calculate the normalization factor and count the max populated state
    for(int em = 0; em < _HILL_WINDOW_TCF_->nF; em++) {
        _tmpCurrPopulation = creal(targetElectronicg[em]*conj(targetElectronicg[em]));
        _tmpVectorNormalizationFactor += _tmpCurrPopulation;
        if(_tmpCurrPopulation > _tmpMaxPopulation) {
            _tmpMaxPopulation = _tmpCurrPopulation;
            _tmpMaxIndex = em;
        }
    }
    _tmpMaxPopulation /= _tmpVectorNormalizationFactor;

    // ! Terms
    for(int em = 0; em < _HILL_WINDOW_TCF_->nF; em++) {
        for(int en = 0; en < _HILL_WINDOW_TCF_->nF; en++) {
            if(em != en) {
                // ! Off-diagonal
                tmp_result = (targetElectronicg[em]*conj(targetElectronicg[en])) / _tmpVectorNormalizationFactor;
                // tmp_result *= _HILL_WINDOW_DYNVAR_->loc_initial_condition_weight[0]; // ! we omit this temporarily, named as tp1
            } else {
                if(_tmpMaxIndex != em) {
                    tmp_result = 0.0;
                    _tmpNormalization += 0.0;
                } else {
                    _tmpProd = 1.0;
                    for(int ek = 0; ek < _HILL_WINDOW_TCF_->nF; ek++) {
                        if(ek != em) {
                            _tmpCurrPopulation = creal(targetElectronicg[ek]*conj(targetElectronicg[ek])) / _tmpVectorNormalizationFactor;
                            _tmpProd *= (_tmpMaxPopulation - _tmpCurrPopulation);
                        }
                    }
                    _tmpProd = pow(_tmpProd, _tmpB);
                    tmp_result = _tmpProd;
                    
                    // _tmpNormalization += _tmpProd; // ! Fix. 
                }
            }
            tmp_result *= (1.0+_HILL_WINDOW_TCF_->nF*gammaD);  // ! rescale the off-diagonal TCFs
            tcf_result[2*(em*_HILL_WINDOW_TCF_->nF+en)] = creal(tmp_result);
            tcf_result[2*(em*_HILL_WINDOW_TCF_->nF+en)+1] = cimag(tmp_result);

            if(em == en) _tmpNormalization += creal(tmp_result);
        }
    }
    tcf_result[2*_HILL_WINDOW_TCF_->nF*_HILL_WINDOW_TCF_->nF] = _tmpNormalization;

    return;
}

void device_hill_window_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {

    return;

}