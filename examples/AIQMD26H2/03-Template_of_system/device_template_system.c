/**
 * @file device_template_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Definiton of device functions of template system (or other self-defined systems)
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/system/template_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _TEMPLATE_SYSTEM_ ((struct template_system*)system)
#define _TEMPLATE_SYSTEM_SRC_ ((struct template_system*)system_src)
#define _TEMPLATE_SYSTEM_DST_ ((struct template_system*)system_dst)

void* device_template_system_allocator() {
    void* system;
    _SAFE_MALLOC_DEVICE_(system,void,1,sizeof(struct template_system));
    return system;
}

void device_template_system_broadcaster(
    void* system_src,
    void* system_dst
) {

    memcpy(system_dst,system_src,sizeof(struct template_system));

    _SAFE_MALLOC_DEVICE_(_TEMPLATE_SYSTEM_DST_->nuclearMass,double,_TEMPLATE_SYSTEM_DST_->nN,sizeof(double));

    memcpy(_TEMPLATE_SYSTEM_DST_->nuclearMass,_TEMPLATE_SYSTEM_SRC_->nuclearMass,_TEMPLATE_SYSTEM_DST_->nN*sizeof(double));

    return;
}

void device_template_system_deallocator(
    void* system
) {

    _SAFE_FREE(_TEMPLATE_SYSTEM_->nuclearMass);
    free(_TEMPLATE_SYSTEM_); system = NULL;

    return;
}

void device_template_system_force_field(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    // call the template force field function indirectly
    // _TEMPLATE_SYSTEM_->template_force_field(
    //     system,
    //     locNuclearX,
    //     locNuclearP,
    //     locdiabPotential,
    //     locdiabdV,
    //     locadiaPotential,
    //     locadiadV,
    //     locNADC1
    // );
    
    // Or you can just implement them in this function directly.

    locdiabPotential[0] = _TEMPLATE_SAC_CONST_A*(1.0-exp(-_TEMPLATE_SAC_CONST_B*fabs(locNuclearX[0])))*((locNuclearX[0]>=0)?1.0:-1.0);
    locdiabPotential[1] = _TEMPLATE_SAC_CONST_C*exp(-_TEMPLATE_SAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
    locdiabPotential[2] = locdiabPotential[1];
    locdiabPotential[3] = -locdiabPotential[0];

    locdiabdV[0] = _TEMPLATE_SAC_CONST_A*_TEMPLATE_SAC_CONST_B*exp(-_TEMPLATE_SAC_CONST_B*fabs(locNuclearX[0]));
    locdiabdV[1] = -2.0*_TEMPLATE_SAC_CONST_C*_TEMPLATE_SAC_CONST_D*locNuclearX[0]*exp(-_TEMPLATE_SAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
    locdiabdV[2] = locdiabdV[1];
    locdiabdV[3] = -locdiabdV[0];
    
    return;
    
}

double* device_template_system_frequency(void* system) {

    // No frequency is defined in the template system
    return NULL;

}

double* device_template_system_beta(void* system) {

    // No beta is defined in the template system
    return NULL;
    
}

double* device_template_system_mass(void* system) {
    
    return _TEMPLATE_SYSTEM_->nuclearMass;

}

// /**
//  * @brief parameter zone
//  * 
//  */

#define _TEMPLATE_SAC_CONST_A 0.01
#define _TEMPLATE_SAC_CONST_B 1.6
#define _TEMPLATE_SAC_CONST_C 0.005

// ! Another way to call...
// /**
//  * @brief The definitions of the template system-related functions on device
//  * 
//  */
// void device_template_system_force_field_SAC(
//     void* system,
//     double* locNuclearX,
//     double* locNuclearP,
//     dcmplx* locdiabPotential,
//     dcmplx* locdiabdV,
//     double* locadiaPotential,
//     double* locadiadV,
//     dcmplx* locNADC1
// ) {

//     locdiabPotential[0] = _TEMPLATE_SAC_CONST_A*(1.0-exp(-_TEMPLATE_SAC_CONST_B*fabs(locNuclearX[0])))*((locNuclearX[0]>=0)?1.0:-1.0);
//     locdiabPotential[1] = _TEMPLATE_SAC_CONST_C*exp(-_TEMPLATE_SAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
//     locdiabPotential[2] = locdiabPotential[1];
//     locdiabPotential[3] = -locdiabPotential[0];

//     locdiabdV[0] = _TEMPLATE_SAC_CONST_A*_TEMPLATE_SAC_CONST_B*exp(-_TEMPLATE_SAC_CONST_B*fabs(locNuclearX[0]));
//     locdiabdV[1] = -2.0*_TEMPLATE_SAC_CONST_C*_TEMPLATE_SAC_CONST_D*locNuclearX[0]*exp(-_TEMPLATE_SAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
//     locdiabdV[2] = locdiabdV[1];
//     locdiabdV[3] = -locdiabdV[0];
    
//     return;
// }
