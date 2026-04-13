#ifndef _HNAF_NAFBCSH_DYNAMICS_H_
#define _HNAF_NAFBCSH_DYNAMICS_H_

/**
 * @file nafbcsh_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in NaF-BCSH
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in NaF-BCSH dynamics.
 * 
 * This is an unstable feature of hNaF.
 * 
 * The NaF (nonadiabatic field) dynamics is introduced in the following articles,
 * B. Wu, X. He and J. Liu J. Phys. Chem. Lett. 15, 2, 644-658 (2024).
 * X. He, X. Cheng, B. Wu and J. Liu J. Phys. Chem. lett. 15, 20, 5452-5466 (2024).
 * 
 * The BCSH (branching-corrected surface hopping) dynamics is implemented by the following article,
 * J. Xu and L. Wang J. Chem. Phys. 150, 164101 (2019).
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
 * @brief defines the necessary information of a NaF-BCSH dynamics
 * 
 */
struct nafbcsh_dynamics {

    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear statesint initialActiveState;             // initial active state of NAFcv

};

/**
 * @brief allocates memory for a NaF-BCSH dynamics on host
 * 
 * @return void*    pointer to the allocated NaF-BCSH dynamics struct
 */
void* host_nafbcsh_dynamics_allocator();

/**
 * @brief parses a dynamics file and writes the corresponding information to a NaF-BCSH dynamics struct
 * 
 * @param[in] dynamics_file     path to the dynamics file
 * @param[in,out] setup         pointer to the setup struct
 * @param[out] dynamics         pointer to the NaF-BCSH dynamics struct
 * @param[in] flag_print        flag for printing the information. 0 for no printing, non-zero for printing
 */
void host_nafbcsh_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief deallocates a NaF-BCSH dynamics struct on host
 * 
 * @param[in] dynamics          pointer to the NaF-BCSH dynamics struct to be deallocated
 */
void host_nafbcsh_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a NaF-BCSH dynamics from source to destination on host
 * 
 * @param[in] dynamics_src      pointer to the source NaF-BCSH dynamics struct
 * @param[out] dynamics_dst     pointer to the destination NaF-BCSH dynamics struct
 */
void host_nafbcsh_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief allocates memory for a NaF-BCSH dynamics on device
 * 
 * @return void*    pointer to the allocated NaF-BCSH dynamics struct
 */
void* _DEVICE_FUNCTION(device_nafbcsh_dynamics_allocator)();

/**
 * @brief broadcasts the information of a NaF-BCSH dynamics from source to destination on device
 * 
 * @param[in] dynamics_src      pointer to the source NaF-BCSH dynamics struct
 * @param[out] dynamics_dst     pointer to the destination NaF-BCSH dynamics struct
 */
void _DEVICE_FUNCTION(device_nafbcsh_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief deallocates a NaF-BCSH dynamics struct on device
 * 
 * @param[in] dynamics          pointer to the NaF-BCSH dynamics struct to be deallocated
 */
void _DEVICE_FUNCTION(device_nafbcsh_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the NaF-BCSH dynamics on device
 * 
 * @param[in] dynamics              pointer to the NaF-BCSH dynamics struct
 * @param[in] setup                 pointer to the setup struct
 * @param[in] system                pointer to the system struct
 * @param[in,out] dynamical_variables   pointer to the dynamical variables struct
 * @param[in] nStep                 number of steps. 0 for initialization.
 * 
 * @return int     return 0 if success, non-zero otherwise
 */
int _DEVICE_FUNCTION(device_nafbcsh_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_NAFBCSH_DYNAMICS_H_