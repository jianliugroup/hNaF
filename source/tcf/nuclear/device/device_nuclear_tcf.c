/**
 * @file device_nuclear_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the nuclear tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/nuclear_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"
\

#define _NUCLEAR_TCF_ ((struct nuclear_tcf*)tcf)
#define _NUCLEAR_TCF_SRC_ ((struct nuclear_tcf*)tcf_src)
#define _NUCLEAR_TCF_DST_ ((struct nuclear_tcf*)tcf_dst)
#define _NUCLEAR_SETUP_ ((struct setup_definition*)setup)
#define _NUCLEAR_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_nuclear_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct nuclear_tcf));
    return tcf;
}

void device_nuclear_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct nuclear_tcf));
    // * Note that the broadcast overwrites _NUCLEAR_TCF_->(list_category/list_mode), so we have
    // *  to allocate that memory in the broadcast function.
    _SAFE_MALLOC_DEVICE_(_NUCLEAR_TCF_DST_->list_category,int,_NUCLEAR_TCF_DST_->ntcfs,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_NUCLEAR_TCF_DST_->list_mode,int,_NUCLEAR_TCF_DST_->ntcfs,sizeof(int));
    memcpy(_NUCLEAR_TCF_DST_->list_category,_NUCLEAR_TCF_SRC_->list_category,_NUCLEAR_TCF_SRC_->ntcfs*sizeof(int));
    memcpy(_NUCLEAR_TCF_DST_->list_mode,_NUCLEAR_TCF_SRC_->list_mode,_NUCLEAR_TCF_SRC_->ntcfs*sizeof(int));
    return;
}

void device_nuclear_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_NUCLEAR_TCF_->list_category);
    _SAFE_FREE(_NUCLEAR_TCF_->list_mode);
    free(_NUCLEAR_TCF_); tcf = NULL;
    return;
}

void device_nuclear_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {
    double _tmpIdentityOperator = 0.0;
    for(int i = 0; i < _NUCLEAR_DYNVAR_->nF; i++) {
        _tmpIdentityOperator += ((double*)electronic_tcf)[(i*_NUCLEAR_DYNVAR_->nF+i)*2];
    }
    for(int intcf = 0; intcf < _NUCLEAR_TCF_->ntcfs; intcf++) {
        if(_NUCLEAR_TCF_->list_category[intcf] > 0) {
            // coordinate
            tcf_result[intcf] =  _tmpIdentityOperator*pow(_NUCLEAR_DYNVAR_->locNuclearX[_NUCLEAR_TCF_->list_mode[intcf]],_NUCLEAR_TCF_->list_category[intcf]);
        } else {
            // momentum
            tcf_result[intcf] =  _tmpIdentityOperator*pow(_NUCLEAR_DYNVAR_->locNuclearP[_NUCLEAR_TCF_->list_mode[intcf]],-_NUCLEAR_TCF_->list_category[intcf]);
        }
    }
    return;
}

void device_nuclear_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {
    return;
}