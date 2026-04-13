#ifndef _HNAF_MASH_DYNAMICS_H_
#define _HNAF_MASH_DYNAMICS_H_

/**
 * @file mash_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in MASH dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in MASH dynamics.
 * 
 * The MASH (mapping approach to surface hopping) dynamics is defined in the following article,
 * J. R. Mannouch and J. O. Richardson J. Chem. Phys. 158, 104111 (2023).
 * 
 * Note that in the original MASH algorithm, a momentum rescaling is done whenever a frustrated hopping occurs.
 * Here we follow the original MASH algorithm.
 * 
 * A legal .sdyn should be in the following format:
 * ```
RepresentationDynamics = <representation>
RepresentationElectronicDynamics = <representation>
```
 *
 * - RepresentationDynamics: Only "adiabatic" is supported, indicating that the dynamics is performed in the adiabatic representation with all variables computed under that.
 * - RepresentationElectronicDynamics: "adiabatic" or "diabatic", indicating that the electronic evolution is performed in the adiabatic or diabatic representation, respectively.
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
 * @brief defines the necessary information of a MASH dynamics
 */
struct mash_dynamics {
    
    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear states

};

/**
 * @brief Allocates memory for a MASH dynamics on host
 * 
 * @param[out] Pointer to the allocated MASH dynamics struct
 * @return void* 
 */
void* host_mash_dynamics_allocator();

/**
 * @brief parses a dynamics file and writes the corresponding information to a MASH dynamics struct
 * 
 * @param[in] dynamics_file     path to the dynamics file
 * @param[in,out] setup         pointer to the setup struct
 * @param[out] dynamics         pointer to the MASH dynamics struct
 * @param[in] flag_print        flag for printing the information. 0 for no printing, 1 for printing
 * @return void
 */
void host_mash_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);
/**
 * @brief deallocates a MASH dynamics struct on host
 * 
 * @param[in] dynamics    pointer to the MASH dynamics struct to be deallocated
 * @return void
 */
void host_mash_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a MASH dynamics from source to destination on host
 * 
 * @param[in] dynamics_src      pointer to the source MASH dynamics struct
 * @param[out] dynamics_dst     pointer to the destination MASH dynamics struct
 * @return void
 */
void host_mash_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief allocates memory for a MASH dynamics on device
 * 
 * @return void* pointer to the allocated MASH dynamics struct
 */
void* _DEVICE_FUNCTION(device_mash_dynamics_allocator)();

/**
 * @brief broadcasts the information of a MASH dynamics from source to destination on device
 * 
 * @param[in] dynamics_src      pointer to the source MASH dynamics struct
 * @param[out] dynamics_dst     pointer to the destination MASH dynamics struct
 * @return void
 */
void _DEVICE_FUNCTION(device_mash_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief deallocates a MASH dynamics struct on device
 * 
 * @param[in] dynamics    pointer to the MASH dynamics struct to be deallocated
 * @return void
 */
void _DEVICE_FUNCTION(device_mash_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the MASH dynamics on device
 * 
 * @param[in] dynamics              pointer to the MASH dynamics struct
 * @param[in] setup                 pointer to the setup struct
 * @param[in] system                pointer to the system struct
 * @param[in,out] dynamical_variables   pointer to the dynamical variables struct
 * @param[in] nStep                 number of steps, 0 for initialization only
 * @return int                      status code. 0 for success, non-zero for failure
 */
int _DEVICE_FUNCTION(device_mash_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_MASH_DYNAMICS_H_