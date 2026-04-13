/**
 * @file device_nuclear_theta_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the nuclear_theta tcf on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/tcf/nuclear_theta_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"
\

#define _NUCLEAR_THETA_TCF_ ((struct nuclear_theta_tcf*)tcf)
#define _NUCLEAR_THETA_TCF_SRC_ ((struct nuclear_theta_tcf*)tcf_src)
#define _NUCLEAR_THETA_TCF_DST_ ((struct nuclear_theta_tcf*)tcf_dst)
#define _NUCLEAR_THETA_SETUP_ ((struct setup_definition*)setup)
#define _NUCLEAR_THETA_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_nuclear_theta_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_DEVICE_(tcf,void,1,sizeof(struct nuclear_theta_tcf));
    return tcf;
}

void device_nuclear_theta_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    memcpy(tcf_dst,tcf_src,sizeof(struct nuclear_theta_tcf));
    // * Note that the broadcast overwrites _NUCLEAR_THETA_TCF_->(list_category/list_mode), so we have
    // *  to allocate that memory in the broadcast function.
    _SAFE_MALLOC_DEVICE_(_NUCLEAR_THETA_TCF_DST_->list_category,int,_NUCLEAR_THETA_TCF_DST_->ntcfs,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_NUCLEAR_THETA_TCF_DST_->list_mode,int,_NUCLEAR_THETA_TCF_DST_->ntcfs,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_NUCLEAR_THETA_TCF_DST_->list_theta,double,_NUCLEAR_THETA_TCF_DST_->ntcfs,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_NUCLEAR_THETA_TCF_DST_->list_state,int,_NUCLEAR_THETA_TCF_DST_->ntcfs,sizeof(int));
    memcpy(_NUCLEAR_THETA_TCF_DST_->list_category,_NUCLEAR_THETA_TCF_SRC_->list_category,_NUCLEAR_THETA_TCF_SRC_->ntcfs*sizeof(int));
    memcpy(_NUCLEAR_THETA_TCF_DST_->list_mode,_NUCLEAR_THETA_TCF_SRC_->list_mode,_NUCLEAR_THETA_TCF_SRC_->ntcfs*sizeof(int));
    memcpy(_NUCLEAR_THETA_TCF_DST_->list_theta,_NUCLEAR_THETA_TCF_SRC_->list_theta,_NUCLEAR_THETA_TCF_SRC_->ntcfs*sizeof(double));
    memcpy(_NUCLEAR_THETA_TCF_DST_->list_state,_NUCLEAR_THETA_TCF_SRC_->list_state,_NUCLEAR_THETA_TCF_SRC_->ntcfs*sizeof(int));
    return;
}

void device_nuclear_theta_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_category);
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_mode);
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_theta);
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_state);
    free(_NUCLEAR_THETA_TCF_); tcf = NULL;
    return;
}

void device_nuclear_theta_tcf_tcf(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
) {
    double _tmpIdentityOperator = 0.0;
    for(int i = 0; i < _NUCLEAR_THETA_DYNVAR_->nF; i++) {
        _tmpIdentityOperator += ((double*)electronic_tcf)[(i*_NUCLEAR_THETA_DYNVAR_->nF+i)*2];
    }
    for(int intcf = 0; intcf < _NUCLEAR_THETA_TCF_->ntcfs; intcf++) {
        switch (_NUCLEAR_THETA_TCF_->list_category[intcf])
        {
        case 1: // coordinate > list_theta
            tcf_result[intcf] = (
                ((double*)electronic_tcf)[
                    2*(
                        _NUCLEAR_THETA_TCF_->list_state[intcf]*_NUCLEAR_THETA_DYNVAR_->nF
                        +_NUCLEAR_THETA_TCF_->list_state[intcf]
                    )
                ]
            )*(
                (
                    _NUCLEAR_THETA_DYNVAR_->locNuclearX[_NUCLEAR_THETA_TCF_->list_mode[intcf]] > _NUCLEAR_THETA_TCF_->list_theta[intcf]
                ) ? 1.0 : 0.0
            );
            break;
        case 2: // momentum > list_theta
            tcf_result[intcf] = (((double*)electronic_tcf)[2*(_NUCLEAR_THETA_TCF_->list_state[intcf]*_NUCLEAR_THETA_DYNVAR_->nF+_NUCLEAR_THETA_TCF_->list_state[intcf])])*((_NUCLEAR_THETA_DYNVAR_->locNuclearP[_NUCLEAR_THETA_TCF_->list_mode[intcf]]>_NUCLEAR_THETA_TCF_->list_theta[intcf])?1.0:0.0);
            break;
        case -1: // coordinate < list_theta
            tcf_result[intcf] = (((double*)electronic_tcf)[2*(_NUCLEAR_THETA_TCF_->list_state[intcf]*_NUCLEAR_THETA_DYNVAR_->nF+_NUCLEAR_THETA_TCF_->list_state[intcf])])*((_NUCLEAR_THETA_DYNVAR_->locNuclearX[_NUCLEAR_THETA_TCF_->list_mode[intcf]]<_NUCLEAR_THETA_TCF_->list_theta[intcf])?1.0:0.0);
            break;
        case -2: // momentum < list_theta
            tcf_result[intcf] = (((double*)electronic_tcf)[2*(_NUCLEAR_THETA_TCF_->list_state[intcf]*_NUCLEAR_THETA_DYNVAR_->nF+_NUCLEAR_THETA_TCF_->list_state[intcf])])*((_NUCLEAR_THETA_DYNVAR_->locNuclearP[_NUCLEAR_THETA_TCF_->list_mode[intcf]]<_NUCLEAR_THETA_TCF_->list_theta[intcf])?1.0:0.0);
            break;
        default:
            printf("[ERROR] device_nuclear_theta_tcf(): Invalid _NUCLEAR_THETA_TCF_->list_category[%d] = %d.\n", intcf, _NUCLEAR_THETA_TCF_->list_category[intcf]);
            printf("[ERROR] device_nuclear_theta_tcf(): Exit with return 1.\n");
            exit(1);
            break;
        }
    }
    return;
}

void device_nuclear_theta_tcf_initializer(
    void* tcf,
    void* dynamical_variables
) {
    return;
}