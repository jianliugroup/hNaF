#ifndef _HNAF_MSMASH_DYNAMICS_H_
#define _HNAF_MSMASH_DYNAMICS_H_

/**
 * @file msmash_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in MS-MASH dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file is an implementation of the multi-state mapping approach to surface hopping (MS-MASH) dynamics.
 *
 * The MS-MASH (multi-state mapping approach to surface hopping) dynamics is defined in the following article,
 * J. E. Runeson and D. E. Manolopoulos J. Chem. Phys. 159, 094115 (2023).
 * 
 * A legal input of the dynamics parser is like:
 * ```
RepresentationDynamics = <representation>
RepresentationElectronicDynamics = <representation>
```
 *
 * `RepresentationDynamics` defines the representation of the dynamics and the nuclear force that is evaluated under.
 * It can only be `adiabatic`.
 * 
 * `RepresentationElectronicDynamics` defines the representation of the electronic evolution, i.e., which set of electronic coordinates are propagated.
 * It can be `diabatic` or `adiabatic`.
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
 * @brief defines the necessary information of a MS-MASH dynamics
 */
struct msmash_dynamics {
    
    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear states

};

/**
 * @brief allocates memory for a MS-MASH dynamics on host
 * 
 * @return void*    pointer to the allocated MS-MASH dynamics struct
 */
void* host_msmash_dynamics_allocator();

/**
 * @brief parses a dynamics file and writes the corresponding information to a MS-MASH dynamics struct
 * 
 * @param[in] dynamics_file     path to the dynamics file
 * @param[in,out] setup         pointer to the setup struct
 * @param[out] dynamics         pointer to the MS-MASH dynamics struct
 * @param[in] flag_print        flag for printing the information. 0 for no printing, 1 for printing.
 */
void host_msmash_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief deallocates a MS-MASH dynamics struct on host
 * 
 * @param[in] dynamics          pointer to the MS-MASH dynamics struct to be deallocated
 */
void host_msmash_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a MS-MASH dynamics from source to destination on host
 * 
 * @param[in] dynamics_src      pointer to the source MS-MASH dynamics struct
 * @param[out] dynamics_dst     pointer to the destination MS-MASH dynamics struct
 */
void host_msmash_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief allocates memory for a MS-MASH dynamics on device
 * 
 * @return void*    pointer to the allocated MS-MASH dynamics struct
 */
void* _DEVICE_FUNCTION(device_msmash_dynamics_allocator)();

/**
 * @brief broadcasts the information of a MS-MASH dynamics from source to destination on device
 * 
 * @param[in] dynamics_src      pointer to the source MS-MASH dynamics struct
 * @param[out] dynamics_dst      pointer to the destination MS-MASH dynamics struct
 */
void _DEVICE_FUNCTION(device_msmash_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief deallocates a MS-MASH dynamics struct on device
 * 
 * @param[in] dynamics          pointer to the MS-MASH dynamics struct to be deallocated
 */
void _DEVICE_FUNCTION(device_msmash_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the MS-MASH dynamics on device
 * 
 * @param[in] dynamics              pointer to the MS-MASH dynamics struct
 * @param[in] setup                 pointer to the setup struct
 * @param[in] system                pointer to the system struct
 * @param[in,out] dynamical_variables   pointer to the dynamical variables struct
 * @param[in] nStep                 number of steps, 0 for initialization only
 * 
 * @return int     return 0 if success, non-zero otherwise
 */
int _DEVICE_FUNCTION(device_msmash_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_MSMASH_DYNAMICS_H_