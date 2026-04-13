/**
 * @file device_ground_state_wigner_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the ground_state wigner nuclear initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/nic/ground_state_wigner_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#define _GROUND_STATE_WIGNER_NIC_ ((struct ground_state_wigner_nic*)nic)
#define _GROUND_STATE_WIGNER_NIC_SRC_ ((struct ground_state_wigner_nic*)nic_src)
#define _GROUND_STATE_WIGNER_NIC_DST_ ((struct ground_state_wigner_nic*)nic_dst)
#define _GROUND_STATE_WIGNER_SETUP_ ((struct setup_definition*)setup)
#define _GROUND_STATE_WIGNER_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_ground_state_wigner_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_DEVICE_(nic,void,1,sizeof(struct ground_state_wigner_nic));
    return nic;
}

void device_ground_state_wigner_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    memcpy(nic_dst,nic_src,sizeof(struct ground_state_wigner_nic));

    _SAFE_MALLOC_DEVICE_(_GROUND_STATE_WIGNER_NIC_DST_->sqrtAlphaList,double,_GROUND_STATE_WIGNER_NIC_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_GROUND_STATE_WIGNER_NIC_DST_->positionList,double,_GROUND_STATE_WIGNER_NIC_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_GROUND_STATE_WIGNER_NIC_DST_->momentumList,double,_GROUND_STATE_WIGNER_NIC_DST_->nN,sizeof(double));

    memcpy(_GROUND_STATE_WIGNER_NIC_DST_->sqrtAlphaList,_GROUND_STATE_WIGNER_NIC_SRC_->sqrtAlphaList,_GROUND_STATE_WIGNER_NIC_DST_->nN*sizeof(double));
    memcpy(_GROUND_STATE_WIGNER_NIC_DST_->positionList,_GROUND_STATE_WIGNER_NIC_SRC_->positionList,_GROUND_STATE_WIGNER_NIC_DST_->nN*sizeof(double));
    memcpy(_GROUND_STATE_WIGNER_NIC_DST_->momentumList,_GROUND_STATE_WIGNER_NIC_SRC_->momentumList,_GROUND_STATE_WIGNER_NIC_DST_->nN*sizeof(double));
    
    return;
}

void device_ground_state_wigner_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_GROUND_STATE_WIGNER_NIC_->sqrtAlphaList);
    _SAFE_FREE(_GROUND_STATE_WIGNER_NIC_->positionList);
    _SAFE_FREE(_GROUND_STATE_WIGNER_NIC_->momentumList);
    free(_GROUND_STATE_WIGNER_NIC_); nic = NULL;

    return;
}

void device_ground_state_wigner_nic_initializer(
    void* nic,
    void* dynamical_variables
) {
    if(_GROUND_STATE_WIGNER_DYNVAR_->locNuclearX == NULL) { _SAFE_MALLOC_DEVICE_(_GROUND_STATE_WIGNER_DYNVAR_->locNuclearX,double,_GROUND_STATE_WIGNER_NIC_->nN,sizeof(double)); }
    if(_GROUND_STATE_WIGNER_DYNVAR_->locNuclearP == NULL) { _SAFE_MALLOC_DEVICE_(_GROUND_STATE_WIGNER_DYNVAR_->locNuclearP,double,_GROUND_STATE_WIGNER_NIC_->nN,sizeof(double)); }

    for(int nk = 0; nk < _GROUND_STATE_WIGNER_NIC_->nN; nk++) {
        _GROUND_STATE_WIGNER_DYNVAR_->locNuclearX[nk] = _GROUND_STATE_WIGNER_NIC_->positionList[nk] + _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG) / _GROUND_STATE_WIGNER_NIC_->sqrtAlphaList[nk] * sqrt(0.5);
        _GROUND_STATE_WIGNER_DYNVAR_->locNuclearP[nk] = _GROUND_STATE_WIGNER_NIC_->momentumList[nk] + _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG) * _GROUND_STATE_WIGNER_NIC_->sqrtAlphaList[nk] * sqrt(0.5);
    }

    return;

}