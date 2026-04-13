#ifndef _HNAF_NAFMPCSH_DYNAMICS_H_
#define _HNAF_NAFMPCSH_DYNAMICS_H_

/**
 * @file nafmpcsh_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in NaF-mPCSH dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in NaF-mPCSH dynamics.
 * This is an unstable AND UNIMPLEMENTED feature of hNaF.
 * 
 * The NaF (nonadiabatic field) dynamics is introduced in the following articles,
 * B. Wu, X. He and J. Liu J. Phys. Chem. Lett. 15, 2, 644-658 (2024).
 * X. He, X. Cheng, B. Wu and J. Liu J. Phys. Chem. lett. 15, 20, 5452-5466 (2024).
 * 
 * The mPCSH (modified phase-corrected surface hopping) dynamics is defined in the following article,
 * N. Shenvi and W. Yang J. Chem. Phys., 137, 22A528 (2012).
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
 * @brief defines the necessary information of a NaF-mPCSH dynamics
 * 
 */
struct nafmpcsh_dynamics {

    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear statesint initialActiveState;             // initial active state of NAFcv

};

/**
 * @brief allocates memory for a NaF-mPCSH dynamics on host
 * 
 * @return void*    pointer to the allocated NaF-mPCSH dynamics struct
 */
void* host_nafmpcsh_dynamics_allocator();

/**
 * @brief parses a dynamics file and writes the corresponding information to a NaF-mPCSH dynamics struct
 * 
 * @param[in] dynamics_file       path to the dynamics file
 * @param[in] setup               pointer to the setup struct
 * @param[in] dynamics            pointer to the NaF-mPCSH dynamics struct
 * @param[in] flag_print          flag for printing the information. 0 for no printing, non-zero for printing
 */
void host_nafmpcsh_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief deallocates a NaF-mPCSH dynamics struct on host
 * 
 * @param dynamics          pointer to the NaF-mPCSH dynamics struct to be deallocated
 */
void host_nafmpcsh_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a NaF-mPCSH dynamics from source to destination on host
 * 
 * @param[in] dynamics_src      pointer to the source NaF-mPCSH dynamics struct
 * @param[out] dynamics_dst     pointer to the destination NaF-mPCSH dynamics struct
 */
void host_nafmpcsh_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief allocates memory for a NaF-mPCSH dynamics on device
 * 
 * @return void*    pointer to the allocated NaF-mPCSH dynamics struct
 */
void* _DEVICE_FUNCTION(device_nafmpcsh_dynamics_allocator)();

/**
 * @brief broadcasts the information of a NaF-mPCSH dynamics from source to destination on device
 * 
 * @param[in] dynamics_src      pointer to the source NaF-mPCSH dynamics struct
 * @param[out] dynamics_dst      pointer to the destination NaF-mPCSH dynamics struct
 */
void _DEVICE_FUNCTION(device_nafmpcsh_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief deallocates a NaF-mPCSH dynamics struct on device
 * 
 * @param[in] dynamics          pointer to the NaF-mPCSH dynamics struct to be deallocated
 */
void _DEVICE_FUNCTION(device_nafmpcsh_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the NaF-mPCSH dynamics on device
 * 
 * @param[in] dynamics              pointer to the NaF-mPCSH dynamics struct
 * @param[in] setup                 pointer to the setup struct
 * @param[in] system                pointer to the system struct
 * @param[in,out] dynamical_variables   pointer to the dynamical variables struct
 * @param[in] nStep                 number of steps. 0 for initialization only
 * 
 * @return int     0 if success, non-zero if failure
 */
int _DEVICE_FUNCTION(device_nafmpcsh_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_NAFMPCSH_DYNAMICS_H_