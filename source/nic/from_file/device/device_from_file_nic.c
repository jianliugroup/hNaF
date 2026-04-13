/**
 * @file device_from_file_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the from-file nuclear initial condition functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/nic/from_file_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#define _FROM_FILE_NIC_ ((struct from_file_nic*)nic)
#define _FROM_FILE_NIC_SRC_ ((struct from_file_nic*)nic_src)
#define _FROM_FILE_NIC_DST_ ((struct from_file_nic*)nic_dst)
#define _FROM_FILE_SETUP_ ((struct setup_definition*)setup)
#define _FROM_FILE_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_from_file_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_DEVICE_(nic,void,1,sizeof(struct from_file_nic));
    return nic;
}

void device_from_file_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    memcpy(nic_dst,nic_src,sizeof(struct from_file_nic));

    _SAFE_MALLOC_DEVICE_(
        _FROM_FILE_NIC_DST_->icList,
        double,
        _FROM_FILE_NIC_DST_->ndph
            *_FROM_FILE_NIC_DST_->nicpb
            * 2
            *_FROM_FILE_NIC_DST_->nN,
        sizeof(double)
    );
    memcpy(
        _FROM_FILE_NIC_DST_->icList,
        _FROM_FILE_NIC_SRC_->icList,
        _FROM_FILE_NIC_DST_->ndph
            *_FROM_FILE_NIC_DST_->nicpb
            * 2
            *_FROM_FILE_NIC_DST_->nN
        *sizeof(double)
    );

    return;

}

void device_from_file_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_FROM_FILE_NIC_->icList);
    free(_FROM_FILE_NIC_); nic = NULL;
    return;
}

void device_from_file_nic_initializer(
    void* nic,
    void* dynamical_variables
) {
    if(_FROM_FILE_DYNVAR_->locNuclearX == NULL) { _SAFE_MALLOC_DEVICE_(_FROM_FILE_DYNVAR_->locNuclearX,double,_FROM_FILE_NIC_->nN,sizeof(double)); }
    if(_FROM_FILE_DYNVAR_->locNuclearP == NULL) { _SAFE_MALLOC_DEVICE_(_FROM_FILE_DYNVAR_->locNuclearP,double,_FROM_FILE_NIC_->nN,sizeof(double)); }

    for(int nk = 0; nk < _FROM_FILE_NIC_->nN; nk++) {
        _FROM_FILE_DYNVAR_->locNuclearX[nk] = _FROM_FILE_NIC_->icList[
            _FROM_FILE_DYNVAR_->deviceIndex
                * _FROM_FILE_NIC_->nicpb
                * 2
                * _FROM_FILE_NIC_->nN
            + _FROM_FILE_DYNVAR_->icIndex
                * 2
                * _FROM_FILE_NIC_->nN
            + nk
        ];
        _FROM_FILE_DYNVAR_->locNuclearP[nk] = _FROM_FILE_NIC_->icList[
            _FROM_FILE_DYNVAR_->deviceIndex
                * _FROM_FILE_NIC_->nicpb
                * 2
                * _FROM_FILE_NIC_->nN
            + _FROM_FILE_DYNVAR_->icIndex
                * 2
                * _FROM_FILE_NIC_->nN
            + _FROM_FILE_NIC_->nN
            + nk
        ];
    }

    return;

}