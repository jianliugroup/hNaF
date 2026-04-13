/**
 * @file device_equilibrium_classical_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the equilibrium classical nuclear initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/nic/equilibrium_classical_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#define _EQUILIBRIUM_CLASSICAL_NIC_ ((struct equilibrium_classical_nic*)nic)
#define _EQUILIBRIUM_CLASSICAL_NIC_SRC_ ((struct equilibrium_classical_nic*)nic_src)
#define _EQUILIBRIUM_CLASSICAL_NIC_DST_ ((struct equilibrium_classical_nic*)nic_dst)
#define _EQUILIBRIUM_CLASSICAL_SETUP_ ((struct setup_definition*)setup)
#define _EQUILIBRIUM_CLASSICAL_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_equilibrium_classical_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_DEVICE_(nic,void,1,sizeof(struct equilibrium_classical_nic));
    return nic;
}

void device_equilibrium_classical_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    memcpy(nic_dst,nic_src,sizeof(struct equilibrium_classical_nic));

    _SAFE_MALLOC_DEVICE_(_EQUILIBRIUM_CLASSICAL_NIC_DST_->sqrtAlphaList,double,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_EQUILIBRIUM_CLASSICAL_NIC_DST_->sqrtQcfList,double,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_EQUILIBRIUM_CLASSICAL_NIC_DST_->positionList,double,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_EQUILIBRIUM_CLASSICAL_NIC_DST_->momentumList,double,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN,sizeof(double));

    memcpy(_EQUILIBRIUM_CLASSICAL_NIC_DST_->sqrtAlphaList,_EQUILIBRIUM_CLASSICAL_NIC_SRC_->sqrtAlphaList,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN*sizeof(double));
    memcpy(_EQUILIBRIUM_CLASSICAL_NIC_DST_->sqrtQcfList,_EQUILIBRIUM_CLASSICAL_NIC_SRC_->sqrtQcfList,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN*sizeof(double));
    memcpy(_EQUILIBRIUM_CLASSICAL_NIC_DST_->positionList,_EQUILIBRIUM_CLASSICAL_NIC_SRC_->positionList,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN*sizeof(double));
    memcpy(_EQUILIBRIUM_CLASSICAL_NIC_DST_->momentumList,_EQUILIBRIUM_CLASSICAL_NIC_SRC_->momentumList,_EQUILIBRIUM_CLASSICAL_NIC_DST_->nN*sizeof(double));
    
    return;
}

void device_equilibrium_classical_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->sqrtAlphaList);
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->sqrtQcfList);
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->positionList);
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->momentumList);
    free(_EQUILIBRIUM_CLASSICAL_NIC_); nic = NULL;

    return;
}

void device_equilibrium_classical_nic_initializer(
    void* nic,
    void* dynamical_variables
) {
    if(_EQUILIBRIUM_CLASSICAL_DYNVAR_->locNuclearX == NULL) { _SAFE_MALLOC_DEVICE_(_EQUILIBRIUM_CLASSICAL_DYNVAR_->locNuclearX,double,_EQUILIBRIUM_CLASSICAL_NIC_->nN,sizeof(double)); }
    if(_EQUILIBRIUM_CLASSICAL_DYNVAR_->locNuclearP == NULL) { _SAFE_MALLOC_DEVICE_(_EQUILIBRIUM_CLASSICAL_DYNVAR_->locNuclearP,double,_EQUILIBRIUM_CLASSICAL_NIC_->nN,sizeof(double)); }

    for(int nk = 0; nk < _EQUILIBRIUM_CLASSICAL_NIC_->nN; nk++) {
        _EQUILIBRIUM_CLASSICAL_DYNVAR_->locNuclearX[nk] = _EQUILIBRIUM_CLASSICAL_NIC_->positionList[nk] + _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG) / _EQUILIBRIUM_CLASSICAL_NIC_->sqrtAlphaList[nk] / _EQUILIBRIUM_CLASSICAL_NIC_->sqrtQcfList[nk];
        _EQUILIBRIUM_CLASSICAL_DYNVAR_->locNuclearP[nk] = _EQUILIBRIUM_CLASSICAL_NIC_->momentumList[nk] + _DEVICE_RAND_NORMAL(_DEVICE_CPE_RNG) * _EQUILIBRIUM_CLASSICAL_NIC_->sqrtAlphaList[nk] / _EQUILIBRIUM_CLASSICAL_NIC_->sqrtQcfList[nk];
    }

    return;

}