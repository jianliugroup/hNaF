/**
 * @file device_scattering_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Definiton of device functions of scattering system (or other self-defined systems)
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/system/scattering_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _SCATTERING_SYSTEM_ ((struct scattering_system*)system)
#define _SCATTERING_SYSTEM_SRC_ ((struct scattering_system*)system_src)
#define _SCATTERING_SYSTEM_DST_ ((struct scattering_system*)system_dst)

void* device_scattering_system_allocator() {
    void* system;
    _SAFE_MALLOC_DEVICE_(system,void,1,sizeof(struct scattering_system));
    return system;
}

void device_scattering_system_broadcaster(
    void* system_src,
    void* system_dst
) {

    memcpy(system_dst,system_src,sizeof(struct scattering_system));

    _SAFE_MALLOC_DEVICE_(_SCATTERING_SYSTEM_DST_->nuclearMass,double,_SCATTERING_SYSTEM_DST_->nN,sizeof(double));

    memcpy(_SCATTERING_SYSTEM_DST_->nuclearMass,_SCATTERING_SYSTEM_SRC_->nuclearMass,_SCATTERING_SYSTEM_DST_->nN*sizeof(double));

    return;
}

void device_scattering_system_deallocator(
    void* system
) {

    _SAFE_FREE(_SCATTERING_SYSTEM_->nuclearMass);
    free(_SCATTERING_SYSTEM_); system = NULL;

    return;
}

void device_scattering_system_force_field(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    // call the scattering force field function indirectly
    _SCATTERING_SYSTEM_->scattering_force_field(
        system,
        locNuclearX,
        locNuclearP,
        locdiabPotential,
        locdiabdV,
        locadiaPotential,
        locadiadV,
        locNADC1
    );

    return;
    
}

double* device_scattering_system_frequency(void* system) {

    // No frequency is defined in the scattering system
    return NULL;

}

double* device_scattering_system_beta(void* system) {

    // No beta is defined in the scattering system
    return NULL;
    
}

double* device_scattering_system_mass(void* system) {
    
    return _SCATTERING_SYSTEM_->nuclearMass;

}

// /**
//  * @brief parameter zone
//  * 
//  */

#define _SCATTERING_SAC_CONST_A 0.01
#define _SCATTERING_SAC_CONST_B 1.6
#define _SCATTERING_SAC_CONST_C 0.005
#define _SCATTERING_SAC_CONST_D 1.0
#define _SCATTERING_DAC_CONST_A 0.1
#define _SCATTERING_DAC_CONST_B 0.28
#define _SCATTERING_DAC_CONST_C 0.015
#define _SCATTERING_DAC_CONST_D 0.06
#define _SCATTERING_SAC_CONST_E 0.05
#define _SCATTERING_ECR_CONST_B 0.9
#define _SCATTERING_ECR_CONST_C 0.1
#define _SCATTERING_ECR_CONST_E -0.0006
#define _SCATTERING_ASYSAC_CONST_A1 0.04
#define _SCATTERING_ASYSAC_CONST_A2 0.01
#define _SCATTERING_ASYSAC_CONST_B 1.0
#define _SCATTERING_ASYSAC_CONST_C 0.005
#define _SCATTERING_ASYSAC_CONST_D 1.0
#define _SCATTERING_ASYSAC_CONST_Q 0.7

#define _SCATTERING_MORSE15CP_CONST_DG_ 0.2
#define _SCATTERING_MORSE15CP_CONST_DE_ 0.05
#define _SCATTERING_MORSE15CP_CONST_DC_ 0.05
#define _SCATTERING_MORSE15CP_CONST_RE_ 3.0
#define _SCATTERING_MORSE15CP_CONST_ALPHA_ 0.4
#define _SCATTERING_MORSE15CP_CONST_LAMBDA_ 1.0
#define _SCATTERING_MORSE15CP_CONST_ETA_ 0.004
#define _SCATTERING_MORSE15CP_CONST_DELTA_ 0.01

/**
 * @brief The definitions of the scattering system-related functions on device
 * 
 */

void device_scattering_system_force_field_SAC(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = _SCATTERING_SAC_CONST_A*(1.0-exp(-_SCATTERING_SAC_CONST_B*fabs(locNuclearX[0])))*((locNuclearX[0]>=0)?1.0:-1.0);
    locdiabPotential[1] = _SCATTERING_SAC_CONST_C*exp(-_SCATTERING_SAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
    locdiabPotential[2] = locdiabPotential[1];
    locdiabPotential[3] = -locdiabPotential[0];

    locdiabdV[0] = _SCATTERING_SAC_CONST_A*_SCATTERING_SAC_CONST_B*exp(-_SCATTERING_SAC_CONST_B*fabs(locNuclearX[0]));
    locdiabdV[1] = -2.0*_SCATTERING_SAC_CONST_C*_SCATTERING_SAC_CONST_D*locNuclearX[0]*exp(-_SCATTERING_SAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
    locdiabdV[2] = locdiabdV[1];
    locdiabdV[3] = -locdiabdV[0];
    
    return;
}

void device_scattering_system_force_field_DAC(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = 0.0;
    locdiabPotential[1] = _SCATTERING_DAC_CONST_C*exp(-_SCATTERING_DAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
    locdiabPotential[2] = locdiabPotential[1];
    locdiabPotential[3] = -_SCATTERING_DAC_CONST_A*exp(-_SCATTERING_DAC_CONST_B*locNuclearX[0]*locNuclearX[0])+_SCATTERING_SAC_CONST_E;

    locdiabdV[0] = 0.0;
    locdiabdV[1] = -2.0*_SCATTERING_DAC_CONST_C*_SCATTERING_DAC_CONST_D*locNuclearX[0]*exp(-_SCATTERING_DAC_CONST_D*locNuclearX[0]*locNuclearX[0]);
    locdiabdV[2] = locdiabdV[1];
    locdiabdV[3] = 2.0*_SCATTERING_DAC_CONST_A*_SCATTERING_DAC_CONST_B*locNuclearX[0]*exp(-_SCATTERING_DAC_CONST_B*locNuclearX[0]*locNuclearX[0]);
    
    return;
}

void device_scattering_system_force_field_ECR(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = _SCATTERING_ECR_CONST_E;
    locdiabPotential[1] = _SCATTERING_ECR_CONST_C*(
        (locNuclearX[0]<0)?
        (exp(_SCATTERING_ECR_CONST_B*locNuclearX[0])):
        (2.0-exp(-_SCATTERING_ECR_CONST_B*locNuclearX[0]))
    );
    locdiabPotential[2] = locdiabPotential[1];
    locdiabPotential[3] = -_SCATTERING_ECR_CONST_E;

    locdiabdV[0] = 0.0;
    locdiabdV[1] = _SCATTERING_ECR_CONST_B*_SCATTERING_ECR_CONST_C*exp(-_SCATTERING_ECR_CONST_B*fabs(locNuclearX[0]));
    locdiabdV[2] = locdiabdV[1];
    locdiabdV[3] = 0.0;
    
    return;
}

void device_scattering_system_force_field_ASYSAC(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = _SCATTERING_ASYSAC_CONST_A1*(1.0+tanh(_SCATTERING_ASYSAC_CONST_B*locNuclearX[0]));
    locdiabPotential[1] = _SCATTERING_ASYSAC_CONST_C*exp(-_SCATTERING_ASYSAC_CONST_D*pow(locNuclearX[0]+_SCATTERING_ASYSAC_CONST_Q,2));
    locdiabPotential[2] = locdiabPotential[1];
    locdiabPotential[3] = _SCATTERING_ASYSAC_CONST_A2*(1.0-tanh(_SCATTERING_ASYSAC_CONST_B*locNuclearX[0]));

    locdiabdV[0] = _SCATTERING_ASYSAC_CONST_A1*_SCATTERING_ASYSAC_CONST_B*pow(cosh(_SCATTERING_ASYSAC_CONST_B*locNuclearX[0]),-2);
    locdiabdV[1] = -2.0*_SCATTERING_ASYSAC_CONST_C*_SCATTERING_ASYSAC_CONST_D*(locNuclearX[0]+_SCATTERING_ASYSAC_CONST_Q)*exp(-_SCATTERING_ASYSAC_CONST_D*pow(locNuclearX[0]+_SCATTERING_ASYSAC_CONST_Q,2));
    locdiabdV[2] = locdiabdV[1];
    locdiabdV[3] = -_SCATTERING_ASYSAC_CONST_A2*_SCATTERING_ASYSAC_CONST_B*pow(cosh(_SCATTERING_ASYSAC_CONST_B*locNuclearX[0]),-2);
    
    return;

}

void device_scattering_system_force_field_Morse3_1_norefl(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = 0.003*pow( 
        1.0-exp(-0.65*(locNuclearX[0]-5.0)),
        2.0
    ) + 0.00;
    locdiabPotential[4] = 0.004*pow(
        1.0-exp(-0.60*(locNuclearX[0]-4.0)),
        2.0
    ) + 0.01;
    locdiabPotential[8] = 0.003*pow(
        1.0-exp(-0.65*(locNuclearX[0]-6.0)),
        2.0
    ) + 0.006;
    locdiabPotential[1] = 0.002*exp(
        -16.0*pow(locNuclearX[0]-3.40,2.0)
    );
    locdiabPotential[5] = 0.002*exp(
        -16.0*pow(locNuclearX[0]-4.80,2.0)
    );
    locdiabPotential[6] = 0.0;
    locdiabPotential[3] = locdiabPotential[1];
    locdiabPotential[7] = locdiabPotential[5];
    locdiabPotential[2] = locdiabPotential[6];
    locdiabdV[0] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-5.0))*(1.0-exp(-0.65*(locNuclearX[0]-5.0)));
    locdiabdV[4] = 2.0*0.60*0.004*exp(-0.60*(locNuclearX[0]-4.0))*(1.0-exp(-0.60*(locNuclearX[0]-4.0)));
    locdiabdV[8] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-6.0))*(1.0-exp(-0.65*(locNuclearX[0]-6.0)));
    locdiabdV[1] = -2.0*0.002*16.0*exp(-16.0*pow(locNuclearX[0]-3.40,2.0))*(locNuclearX[0]-3.40);
    locdiabdV[5] = -2.0*0.002*16.0*exp(-16.0*pow(locNuclearX[0]-4.80,2.0))*(locNuclearX[0]-4.80);
    locdiabdV[6] = 0.0;
    locdiabdV[3] = locdiabdV[1];
    locdiabdV[7] = locdiabdV[5];
    locdiabdV[2] = locdiabdV[6];
    
    return;

}

void device_scattering_system_force_field_Morse3_2_norefl(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = 0.020*pow(
        1.0-exp(-0.65*(locNuclearX[0]-4.5)),
        2.0
    ) + 0.00;
    locdiabPotential[4] = 0.010*pow(
        1.0-exp(-0.40*(locNuclearX[0]-4.0)),
        2.0
    ) + 0.01;
    locdiabPotential[8] = 0.003*pow(
        1.0-exp(-0.65*(locNuclearX[0]-4.4)),
        2.0
    ) + 0.02;
    locdiabPotential[1] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-3.66,2.0)
    );
    locdiabPotential[5] = 0.0;
    locdiabPotential[6] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-3.34,2.0)
    );
    locdiabPotential[3] = locdiabPotential[1];
    locdiabPotential[7] = locdiabPotential[5];
    locdiabPotential[2] = locdiabPotential[6];
    locdiabdV[0] = 2.0*0.65*0.020*exp(-0.65*(locNuclearX[0]-4.5))*(1.0-exp(-0.65*(locNuclearX[0]-4.5)));
    locdiabdV[4] = 2.0*0.40*0.010*exp(-0.40*(locNuclearX[0]-4.0))*(1.0-exp(-0.40*(locNuclearX[0]-4.0)));
    locdiabdV[8] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-4.4))*(1.0-exp(-0.65*(locNuclearX[0]-4.4)));
    locdiabdV[1] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-3.66,2.0))*(locNuclearX[0]-3.66);
    locdiabdV[5] = 0.0;
    locdiabdV[6] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-3.34,2.0))*(locNuclearX[0]-3.34);
    locdiabdV[3] = locdiabdV[1];
    locdiabdV[7] = locdiabdV[5];
    locdiabdV[2] = locdiabdV[6];

    return;

}

void device_scattering_system_force_field_Morse3_3_norefl(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = 0.020*pow(
        1.0-exp(-0.40*(locNuclearX[0]-4.0)),
        2.0
    ) + 0.02;
    locdiabPotential[4] = 0.020*pow(
        1.0-exp(-0.65*(locNuclearX[0]-4.5)),
        2.0
    ) + 0.00;
    locdiabPotential[8] = 0.003*pow(

        1.0-exp(-0.65*(locNuclearX[0]-6.0)),
        2.0
    ) + 0.02;
    locdiabPotential[1] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-3.40,2.0)
    );
    locdiabPotential[5] = 0.0;
    locdiabPotential[6] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-4.97,2.0)
    );
    locdiabPotential[3] = locdiabPotential[1];
    locdiabPotential[7] = locdiabPotential[5];
    locdiabPotential[2] = locdiabPotential[6];
    locdiabdV[0] = 2.0*0.40*0.020*exp(-0.40*(locNuclearX[0]-4.0))*(1.0-exp(-0.40*(locNuclearX[0]-4.0)));
    locdiabdV[4] = 2.0*0.65*0.020*exp(-0.65*(locNuclearX[0]-4.5))*(1.0-exp(-0.65*(locNuclearX[0]-4.5)));
    locdiabdV[8] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-6.0))*(1.0-exp(-0.65*(locNuclearX[0]-6.0)));
    locdiabdV[1] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-3.40,2.0))*(locNuclearX[0]-3.40);
    locdiabdV[5] = 0.0;
    locdiabdV[6] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-4.97,2.0))*(locNuclearX[0]-4.97);
    locdiabdV[3] = locdiabdV[1];
    locdiabdV[7] = locdiabdV[5];
    locdiabdV[2] = locdiabdV[6];

    return;

}

void device_scattering_system_force_field_Morse3_1_refl(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = 0.003*pow( 
        1.0-exp(-0.65*(locNuclearX[0]-5.0)),
        2.0
    ) + 0.00;
    locdiabPotential[4] = 0.004*pow(
        1.0-exp(-0.60*(locNuclearX[0]-4.0)),
        2.0
    ) + 0.01;
    locdiabPotential[8] = 0.003*pow(
        1.0-exp(-0.65*(locNuclearX[0]-6.0)),
        2.0
    ) + 0.006;
    locdiabPotential[1] = 0.002*exp(
        -16.0*pow(locNuclearX[0]-3.40,2.0)
    );
    locdiabPotential[5] = 0.002*exp(
        -16.0*pow(locNuclearX[0]-4.80,2.0)
    );
    locdiabPotential[6] = 0.0;
    locdiabPotential[3] = locdiabPotential[1];
    locdiabPotential[7] = locdiabPotential[5];
    locdiabPotential[2] = locdiabPotential[6];
    locdiabdV[0] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-5.0))*(1.0-exp(-0.65*(locNuclearX[0]-5.0)));
    locdiabdV[4] = 2.0*0.60*0.004*exp(-0.60*(locNuclearX[0]-4.0))*(1.0-exp(-0.60*(locNuclearX[0]-4.0)));
    locdiabdV[8] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-6.0))*(1.0-exp(-0.65*(locNuclearX[0]-6.0)));
    locdiabdV[1] = -2.0*0.002*16.0*exp(-16.0*pow(locNuclearX[0]-3.40,2.0))*(locNuclearX[0]-3.40);
    locdiabdV[5] = -2.0*0.002*16.0*exp(-16.0*pow(locNuclearX[0]-4.80,2.0))*(locNuclearX[0]-4.80);
    locdiabdV[6] = 0.0;
    locdiabdV[3] = locdiabdV[1];
    locdiabdV[7] = locdiabdV[5];
    locdiabdV[2] = locdiabdV[6];

    
    // System-specific Morse rebounce, attatched to force
    // reflect: note that Morse potential always require Q > 0
    if(locNuclearX[0] < 0 && locNuclearP[0] < 0)
        locNuclearP[0] = -locNuclearP[0];
    
    return;

}

void device_scattering_system_force_field_Morse3_2_refl(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = 0.020*pow(
        1.0-exp(-0.65*(locNuclearX[0]-4.5)),
        2.0
    ) + 0.00;
    locdiabPotential[4] = 0.010*pow(
        1.0-exp(-0.40*(locNuclearX[0]-4.0)),
        2.0
    ) + 0.01;
    locdiabPotential[8] = 0.003*pow(
        1.0-exp(-0.65*(locNuclearX[0]-4.4)),
        2.0
    ) + 0.02;
    locdiabPotential[1] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-3.66,2.0)
    );
    locdiabPotential[5] = 0.0;
    locdiabPotential[6] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-3.34,2.0)
    );
    locdiabPotential[3] = locdiabPotential[1];
    locdiabPotential[7] = locdiabPotential[5];
    locdiabPotential[2] = locdiabPotential[6];
    locdiabdV[0] = 2.0*0.65*0.020*exp(-0.65*(locNuclearX[0]-4.5))*(1.0-exp(-0.65*(locNuclearX[0]-4.5)));
    locdiabdV[4] = 2.0*0.40*0.010*exp(-0.40*(locNuclearX[0]-4.0))*(1.0-exp(-0.40*(locNuclearX[0]-4.0)));
    locdiabdV[8] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-4.4))*(1.0-exp(-0.65*(locNuclearX[0]-4.4)));
    locdiabdV[1] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-3.66,2.0))*(locNuclearX[0]-3.66);
    locdiabdV[5] = 0.0;
    locdiabdV[6] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-3.34,2.0))*(locNuclearX[0]-3.34);
    locdiabdV[3] = locdiabdV[1];
    locdiabdV[7] = locdiabdV[5];
    locdiabdV[2] = locdiabdV[6];

    
    // System-specific Morse rebounce, attatched to force
    // reflect: note that Morse potential always require Q > 0
    if(locNuclearX[0] < 0 && locNuclearP[0] < 0)
        locNuclearP[0] = -locNuclearP[0];
    
    return;

}

void device_scattering_system_force_field_Morse3_3_refl(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {

    locdiabPotential[0] = 0.020*pow(
        1.0-exp(-0.40*(locNuclearX[0]-4.0)),
        2.0
    ) + 0.02;
    locdiabPotential[4] = 0.020*pow(
        1.0-exp(-0.65*(locNuclearX[0]-4.5)),
        2.0
    ) + 0.00;
    locdiabPotential[8] = 0.003*pow(

        1.0-exp(-0.65*(locNuclearX[0]-6.0)),
        2.0
    ) + 0.02;
    locdiabPotential[1] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-3.40,2.0)
    );
    locdiabPotential[5] = 0.0;
    locdiabPotential[6] = 0.005*exp(
        -32.0*pow(locNuclearX[0]-4.97,2.0)
    );
    locdiabPotential[3] = locdiabPotential[1];
    locdiabPotential[7] = locdiabPotential[5];
    locdiabPotential[2] = locdiabPotential[6];
    locdiabdV[0] = 2.0*0.40*0.020*exp(-0.40*(locNuclearX[0]-4.0))*(1.0-exp(-0.40*(locNuclearX[0]-4.0)));
    locdiabdV[4] = 2.0*0.65*0.020*exp(-0.65*(locNuclearX[0]-4.5))*(1.0-exp(-0.65*(locNuclearX[0]-4.5)));
    locdiabdV[8] = 2.0*0.65*0.003*exp(-0.65*(locNuclearX[0]-6.0))*(1.0-exp(-0.65*(locNuclearX[0]-6.0)));
    locdiabdV[1] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-3.40,2.0))*(locNuclearX[0]-3.40);
    locdiabdV[5] = 0.0;
    locdiabdV[6] = -2.0*0.005*32.0*exp(-32.0*pow(locNuclearX[0]-4.97,2.0))*(locNuclearX[0]-4.97);
    locdiabdV[3] = locdiabdV[1];
    locdiabdV[7] = locdiabdV[5];
    locdiabdV[2] = locdiabdV[6];

    // System-specific Morse rebounce, attatched to force
    // reflect: note that Morse potential always require Q > 0
    if(locNuclearX[0] < 0 && locNuclearP[0] < 0)
        locNuclearP[0] = -locNuclearP[0];
    
    return;

}

void device_scattering_system_force_field_Morse15CP(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {
    // The coupling-modified 15-state Morse potential is defined in the following blocks,
    // Potential (1,1), (2:15,1), (1,2:15), (2:15,2:15) (diagonal, off-diagonal)
    // 1. (1,1)-block
    double _tmpexp = exp(
        -_SCATTERING_MORSE15CP_CONST_ALPHA_ * (locNuclearX[0] - _SCATTERING_MORSE15CP_CONST_RE_)
    ), _tmpR1n, _tmpReexp = exp(_SCATTERING_MORSE15CP_CONST_ALPHA_*_SCATTERING_MORSE15CP_CONST_RE_);
    locdiabPotential[0] = _SCATTERING_MORSE15CP_CONST_DG_ * pow(
        _tmpexp - 1.0,
        2.0
    );
    locdiabdV[0] = -2.0 * _SCATTERING_MORSE15CP_CONST_ALPHA_ * _SCATTERING_MORSE15CP_CONST_DG_ * (
        _tmpexp - 1.0
    ) * _tmpexp;

    // 2. All the remaining blocks
    for(int em = 1; em < 15; em++) {

        // ! 2.3 Calculate the potential corresponding (2:15,1)
        // ! Note that the copy is cast outside
        _tmpR1n = -log(
            (
                (
                    2.0*_tmpReexp+1.0/_SCATTERING_MORSE15CP_CONST_DG_-sqrt(
                        pow(2.0*_tmpReexp+1.0/_SCATTERING_MORSE15CP_CONST_DG_,2.0)-4.0*_tmpReexp*_tmpReexp*(1.0-(_SCATTERING_MORSE15CP_CONST_ETA_*(em+1)+_SCATTERING_MORSE15CP_CONST_DE_)/_SCATTERING_MORSE15CP_CONST_DG_)
                    )
                ) / 2.0 / _tmpReexp / _tmpReexp
            )
        ) / _SCATTERING_MORSE15CP_CONST_ALPHA_;
        locdiabPotential[em*15+0] = _SCATTERING_MORSE15CP_CONST_DC_*exp(
            -_SCATTERING_MORSE15CP_CONST_LAMBDA_*pow(locNuclearX[0]-_tmpR1n,2.0)
        );
        locdiabdV[em*15+0] = -2.0*_SCATTERING_MORSE15CP_CONST_LAMBDA_*(locNuclearX[0]-_tmpR1n)*locdiabPotential[em*15+0];

        // 2.2 Calculate the off-diagonal potential of (2:15,2:15)
        for(int en = 1; en < 15; en++) {
            if(en != em) {
                locdiabPotential[em*15+en] = _SCATTERING_MORSE15CP_CONST_DELTA_;
                locdiabdV[em*15+en] = 0.0;
            } else {
                // 2.1 Calculate the on-diagonal potential
                locdiabPotential[em*15+em] = exp(-_SCATTERING_MORSE15CP_CONST_ALPHA_*locNuclearX[0])+_SCATTERING_MORSE15CP_CONST_ETA_*(em+1)+_SCATTERING_MORSE15CP_CONST_DE_;
                locdiabdV[em*15+em] = -_SCATTERING_MORSE15CP_CONST_ALPHA_*exp(-_SCATTERING_MORSE15CP_CONST_ALPHA_*locNuclearX[0]);
            }
        }

    }
    // ! 2.3 Copy the potential to (1,2:15)
    for(int em = 1; em < 15; em++) {
        locdiabPotential[0*15+em] = locdiabPotential[em*15+0];
        locdiabdV[0*15+em] = locdiabdV[em*15+0];
    }


}