/**
 * @file device_pure_electronic_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines pure electronic system functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/system/pure_electronic_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _PURE_ELECTRONIC_SYSTEM_ ((struct pure_electronic_system*)system)
#define _PURE_ELECTRONIC_SYSTEM_SRC_ ((struct pure_electronic_system*)system_src)
#define _PURE_ELECTRONIC_SYSTEM_DST_ ((struct pure_electronic_system*)system_dst)

void* device_pure_electronic_system_allocator() {
    void* system;
    _SAFE_MALLOC_DEVICE_(system,void,1,sizeof(struct pure_electronic_system));
    return system;
}

void device_pure_electronic_system_broadcaster(
    void* system_src,
    void* system_dst
) {

    memcpy(system_dst,system_src,sizeof(struct pure_electronic_system));

    _SAFE_MALLOC_DEVICE_(_PURE_ELECTRONIC_SYSTEM_DST_->systemHamiltonian,dcmplx,_PURE_ELECTRONIC_SYSTEM_DST_->nF*_PURE_ELECTRONIC_SYSTEM_DST_->nF,sizeof(dcmplx));

    memcpy(_PURE_ELECTRONIC_SYSTEM_DST_->systemHamiltonian,_PURE_ELECTRONIC_SYSTEM_SRC_->systemHamiltonian,_PURE_ELECTRONIC_SYSTEM_DST_->nF*_PURE_ELECTRONIC_SYSTEM_DST_->nF*sizeof(dcmplx));

    return;
}

void device_pure_electronic_system_deallocator(
    void* system
) {

    _SAFE_FREE(_PURE_ELECTRONIC_SYSTEM_->systemHamiltonian);
    free(_PURE_ELECTRONIC_SYSTEM_); system = NULL;

    return;
}

void device_pure_electronic_system_force_field(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    memcpy(locdiabPotential,_PURE_ELECTRONIC_SYSTEM_->systemHamiltonian,_PURE_ELECTRONIC_SYSTEM_->nF*_PURE_ELECTRONIC_SYSTEM_->nF*sizeof(dcmplx));
    return;
    
}

double* device_pure_electronic_system_frequency(void* system) {
    return NULL;    // * Nothing is returned since the pure electronic system does not have any nuclear HO frequency.
}

double* device_pure_electronic_system_beta(void* system) {
    return NULL;    // * Nothing is returned since the pure electronic system does not have any bath.
}

double* device_pure_electronic_system_mass(void* system) {
    return NULL;    // * Nothing is returned since the pure electronic system does not have any mass.
}
