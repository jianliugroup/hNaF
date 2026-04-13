#ifndef _HNAF_SCATTERING_SYSTEM_H_
#define _HNAF_SCATTERING_SYSTEM_H_

/**
 * @file scattering_system.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the scattering systems
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for a scattering system.
 * The models are presetted and can be selected in the sys file.
 * A legal input is as follows,
 *```
Scattering_model_type = <model>
```
 * Available models include
 * - Tully_SAC (Tully's single avoided crossing model, 2 states 1-mode)
 * - Tully_DAC (Tully's dual avoided crossing model, 2 states 1-mode)
 * - Tully_ECR (Tully's extended coupling with reflection model, 2 states 1-mode)
 * - Tully_ASYSAC (An asymmetric single avoided crossing model, 2 states 1-mode)
 * - Morse3_1_norefl (Miller's 3-state 1-mode Morse potential model-1 without reflection at R=0)
 * - Morse3_1_refl (Miller's 3-state 1-mode Morse potential model-1 with reflection at R=0)
 * - Morse3_2_norefl (Miller's 3-state 1-mode Morse potential model-2 without reflection at R=0)
 * - Morse3_2_refl (Miller's 3-state 1-mode Morse potential model-2 with reflection at R=0)
 * - Morse3_3_norefl (Miller's 3-state 1-mode Morse potential model-3 without reflection at R=0)
 * - Morse3_3_refl (Miller's 3-state 1-mode Morse potential model-3 with reflection at R=0)
 * - Morse15cp (A 15-state 1-mode Morse potential model)
 * - (more models can be added easily)
 * 
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <memory.h>
#include <string.h>
#include <complex.h>

#include "../util/util_simple.h"

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

/**
 * @brief defines the necessary information of a scattering system
 * 
 */
struct scattering_system {
    
    int nN;                                     // number of modes
    int nF;                                     // number of electronic states

    double* nuclearMass;                        // nuclear mass
    void (*scattering_force_field)(
        void* system,
        double* locNuclearX,
        double* locNuclearP,
        dcmplx* locdiabPotential,
        dcmplx* locdiabdV,
        double* locadiaPotential,
        double* locadiadV,
        dcmplx* locNADC1
    );                                          // scattering force field defined by a functional pointer. Selected in the parser.
    
};

/**
 * @brief allocates memory for a scattering system struct on host
 * 
 * @return void*    pointer to the scattering system struct
 */
void* host_scattering_system_allocator();

/**
 * @brief parses a sys file and writes the corresponding information to a scattering system struct
 * 
 * @param[in] system_file   path to the nic file
 * @param[in] setup         pointer to the setup struct
 * @param[out] system        pointer to the system struct
 * @param[in] flag_print     flag for printing outputs. 0 for no printing, 1 for printing.
 */
void host_scattering_system_parser(
    char* system_file,
    void* setup,
    void* scattering_system,
    int flag_print
);

/**
 * @brief deallocates a scattering system struct on host
 * 
 * @param[out] system        pointer to the scattering system struct to be deallocated
 */
void host_scattering_system_deallocator(
    void* system
);

/**
 * @brief broadcasts the information of a scattering system struct from source to destination on host
 * 
 * @param[in] system_src    pointer to the source scattering system struct
 * @param[out] system_dst    pointer to the destination scattering system struct
 */
void* _DEVICE_FUNCTION(device_scattering_system_allocator)();

/**
 * @brief broadcasts the information of a scattering system struct from source to destination on device
 * 
 * @param[in] system_src    pointer to the source scattering system struct
 * @param[out] system_dst    pointer to the destination scattering system struct
 */
void host_scattering_system_broadcaster(
    void* system_src,
    void* system_dst
);

/**
 * @brief allocates memory for a scattering system struct on device
 * 
 * @return void*    pointer to the scattering system struct
 */
void _DEVICE_FUNCTION(device_scattering_system_broadcaster)(
    void* system_src,
    void* system_dst
);

/**
 * @brief deallocates a scattering system struct on device
 * 
 * @param[out] system        pointer to the scattering system struct to be deallocated
 */
void _DEVICE_FUNCTION(device_scattering_system_deallocator)(
    void* system
);

/**
 * @brief generates the potential and force matrix of a scattering system struct
 * 
 * @param[in] system        pointer to the scattering system struct
 * @param[in] locNuclearX   pointer to the nuclear coordinates (NULL)
 * @param[in] locNuclearP   pointer to the nuclear momentums (NULL)
 * @param[out] locdiabPotential  pointer to the electronic hamiltonian V (F*F)
 * @param[out] locdiabdV     pointer to the coordinate gradient of V (NULL)
 * @param[out] locadiaPotential  pointer to the adiabatic PES E (NULL)
 * @param[out] locadiadV     pointer to the coordinate gradient of E (NULL)
 * @param[out] locNADC1      pointer to the 1st nonadiabatic coupling (NULL)
 */
void _DEVICE_FUNCTION(device_scattering_system_force_field)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

/**
 * @brief returns the nuclear harmonic oscillators frequency of a scattering system on host
 * 
 * @param[in] system pointer to the scattering system struct
 * @return frequencies of nuclear degrees of freedom (NULL)
 */
double* host_scattering_system_frequency(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a scattering system on host
 * 
 * @param[in] system pointer to the scattering system struct
 * @return inverse temperature of nuclear degrees of freedom (NULL)
 */
double* host_scattering_system_beta(
    void* system
);

/**
 * @brief returns the nuclear mass of a scattering system on host
 * 
 * @param[in] system pointer to the scattering system struct
 * @return mass of nuclear degrees of freedom (NULL)
 */
double* host_scattering_system_mass(
    void* system
);

/**
 * @brief returns the nuclear harmonic oscillators frequency of a scattering system on device
 * 
 * @param[in] system pointer to the scattering system struct
 * @return frequencies of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_scattering_system_frequency)(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a scattering system on device 
 * 
 * @param[in] system pointer to the scattering system struct
 * @return inverse temperature of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_scattering_system_beta)(
    void* system
);

/**
 * @brief returns the nuclear mass of a scattering system on device
 * 
 * @param[in] system pointer to the scattering system struct
 * @return mass of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_scattering_system_mass)(
    void* system
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_SAC)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_DAC)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_ECR)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_ASYSAC)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_1_norefl)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_1_refl)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_2_norefl)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_2_refl)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_3_norefl)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_3_refl)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

void _DEVICE_FUNCTION(device_scattering_system_force_field_Morse15CP)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

#endif //_HNAF_SCATTERING_SYSTEM_H_