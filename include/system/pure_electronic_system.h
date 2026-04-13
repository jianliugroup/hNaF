#ifndef _HNAF_PURE_ELECTRONIC_SYSTEM_H_
#define _HNAF_PURE_ELECTRONIC_SYSTEM_H_

/**
 * @file pure_electronic_system.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the pure electronic system
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for a pure electronic system.
 * The system is defined under diabatic representation as no nuclear degrees of freedom are involved.
 * A legal input is as followsL
 *```
Number_of_electronic_states = <nF>
System_Hamiltonian
<Re H_11> <Im H_11> <Re H_12> <Im H_12> ... <Re H_1nF> <Im H_1nF>
<Re H_21> <Im H_21> <Re H_22> <Im H_22> ... <Re H_2nF> <Im H_2n
F>
...
<Re H_nF1> <Im H_nF1> <Re H_nF2> <Im H_nF2> ... <Re H_nFnF> <Im H_nFnF>
```
 * Number of electronic states (nF) is a positive integer.
 * System Hamiltonian is a nF*nF complex Hermitian matrix.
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
 * @brief defines the necessary information of a pure electronic system
 * 
 */
struct pure_electronic_system {
    
    dcmplx* systemHamiltonian;                  // system Hamiltonian, nF*nF
    int nF;                                     // number of electronic states

};

/**
 * @brief allocates memory for a pure electronic system struct on host
 * 
 * @return void*    pointer to the pure electronic system struct
 */
void* host_pure_electronic_system_allocator();

/**
 * @brief parses a sys file and writes the corresponding information to a pure electronic system struct
 * 
 * @param[in] system_file   path to the nic file
 * @param[in] setup         pointer to the setup struct
 * @param[out] system        pointer to the system struct
 * @param[in] flag_print     flag for printing outputs. 0 for no printing, 1 for printing
 */
void host_pure_electronic_system_parser(
    char* system_file,
    void* setup,
    void* pure_electronic_system,
    int flag_print
);

/**
 * @brief deallocates a pure electronic system struct on host
 * 
 * @param[out] system        pointer to the pure electronic system struct to be deallocated
 */
void host_pure_electronic_system_deallocator(
    void* system
);

/**
 * @brief broadcasts the information of a pure electronic system struct from source to destination on host
 * 
 * @param[in] system_src    pointer to the source pure electronic system struct
 * @param[out] system_dst    pointer to the destination pure electronic system struct
 */
void host_pure_electronic_system_broadcaster(
    void* system_src,
    void* system_dst
);

/**
 * @brief broadcasts the information of a pure electronic system struct from source to destination on device
 * 
 * @param[in] system_src    pointer to the source pure electronic system struct
 * @param[out] system_dst    pointer to the destination pure electronic system struct
 */
void _DEVICE_FUNCTION(device_pure_electronic_system_broadcaster)(
    void* system_src,
    void* system_dst
);

/**
 * @brief allocates memory for a pure electronic system struct on device
 * 
 * @return void*    pointer to the pure electronic system struct
 */
void* _DEVICE_FUNCTION(device_pure_electronic_system_allocator)();

/**
 * @brief deallocates a pure electronic system struct on device
 * 
 * @param[out] system        pointer to the pure electronic system struct to be deallocated
 */
void _DEVICE_FUNCTION(device_pure_electronic_system_deallocator)(
    void* system
);

/**
 * @brief generates the potential and force matrix of a pure electronic system struct
 * 
 * @param[in] system        pointer to the pure electronic system struct
 * @param[in] locNuclearX   pointer to the nuclear coordinates (NULL)
 * @param[in] locNuclearP   pointer to the nuclear momentums (NULL)
 * @param[out] locdiabPotential  pointer to the electronic hamiltonian V (F*F)
 * @param[out] locdiabdV     pointer to the coordinate gradient of V (NULL)
 * @param[out] locadiaPotential  pointer to the adiabatic PES E (NULL)
 * @param[out] locadiadV     pointer to the coordinate gradient of E (NULL)
 * @param[out] locNADC1      pointer to the 1st nonadiabatic coupling (NULL)
 */
void _DEVICE_FUNCTION(device_pure_electronic_system_force_field)(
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
 * @brief returns the nuclear harmonic oscillators frequency of a pure electronic system on host
 * 
 * @param[in] system pointer to the pure electronic system struct
 * @return frequencies of nuclear degrees of freedom (NULL)
 */
double* host_pure_electronic_system_frequency(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a pure electronic system on host
 * 
 * @param[in] system pointer to the pure electronic system struct
 * @return inverse temperature of nuclear degrees of freedom (NULL)
 */
double* host_pure_electronic_system_beta(
    void* system
);

/**
 * @brief returns the nuclear mass of a pure electronic system on host
 * 
 * @param[in] system pointer to the pure electronic system struct
 * @return mass of nuclear degrees of freedom (NULL)
 */
double* host_pure_electronic_system_mass(
    void* system
);

/**
 * @brief returns the nuclear harmonic oscillators frequency of a pure electronic system on device
 * 
 * @param[in] system pointer to the pure electronic system struct
 * @return frequencies of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_pure_electronic_system_frequency)(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a pure electronic system on device 
 * 
 * @param[in] system pointer to the pure electronic system struct
 * @return inverse temperature of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_pure_electronic_system_beta)(
    void* system
);

/**
 * @brief returns the nuclear mass of a pure electronic system on device
 * 
 * @param[in] system pointer to the pure electronic system struct
 * @return mass of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_pure_electronic_system_mass)(
    void* system
);

#endif //_HNAF_PURE_ELECTRONIC_SYSTEM_H_