/**
 * @file device_single_point_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the single-point nuclear initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/nic/single_point_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#define _SINGLE_POINT_NIC_ ((struct single_point_nic*)nic)
#define _SINGLE_POINT_NIC_SRC_ ((struct single_point_nic*)nic_src)
#define _SINGLE_POINT_NIC_DST_ ((struct single_point_nic*)nic_dst)
#define _SINGLE_POINT_SETUP_ ((struct setup_definition*)setup)
#define _SINGLE_POINT_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_single_point_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_DEVICE_(nic,void,1,sizeof(struct single_point_nic));
    return nic;
}

void device_single_point_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    memcpy(nic_dst,nic_src,sizeof(struct single_point_nic));

    _SAFE_MALLOC_DEVICE_(_SINGLE_POINT_NIC_DST_->positionList,double,_SINGLE_POINT_NIC_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_SINGLE_POINT_NIC_DST_->momentumList,double,_SINGLE_POINT_NIC_DST_->nN,sizeof(double));

    memcpy(_SINGLE_POINT_NIC_DST_->positionList,_SINGLE_POINT_NIC_SRC_->positionList,_SINGLE_POINT_NIC_DST_->nN*sizeof(double));
    memcpy(_SINGLE_POINT_NIC_DST_->momentumList,_SINGLE_POINT_NIC_SRC_->momentumList,_SINGLE_POINT_NIC_DST_->nN*sizeof(double));
    
    return;
}

void device_single_point_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_SINGLE_POINT_NIC_->positionList);
    _SAFE_FREE(_SINGLE_POINT_NIC_->momentumList);
    free(_SINGLE_POINT_NIC_); nic = NULL;

    return;
}

void device_single_point_nic_initializer(
    void* nic,
    void* dynamical_variables
) {
    if(_SINGLE_POINT_DYNVAR_->locNuclearX == NULL) { _SAFE_MALLOC_DEVICE_(_SINGLE_POINT_DYNVAR_->locNuclearX,double,_SINGLE_POINT_NIC_->nN,sizeof(double)); }
    if(_SINGLE_POINT_DYNVAR_->locNuclearP == NULL) { _SAFE_MALLOC_DEVICE_(_SINGLE_POINT_DYNVAR_->locNuclearP,double,_SINGLE_POINT_NIC_->nN,sizeof(double)); }

    for(int nk = 0; nk < _SINGLE_POINT_NIC_->nN; nk++) {
        _SINGLE_POINT_DYNVAR_->locNuclearX[nk] = _SINGLE_POINT_NIC_->positionList[nk];
        _SINGLE_POINT_DYNVAR_->locNuclearP[nk] = _SINGLE_POINT_NIC_->momentumList[nk];
    }

    return;

}