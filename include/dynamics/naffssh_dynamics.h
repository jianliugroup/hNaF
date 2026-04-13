#ifndef _HNAF_NAFFSSH_DYNAMICS_H_
#define _HNAF_NAFFSSH_DYNAMICS_H_

/**
 * @file naffssh_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in NaF-FSSH dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in NaF-FSSH dynamics.
 * 
 * The NaF (nonadiabatic field) dynamics is introduced in the following articles,
 * B. Wu, X. He and J. Liu J. Phys. Chem. Lett. 15, 2, 644-658 (2024).
 * X. He, X. Cheng, B. Wu and J. Liu J. Phys. Chem. lett. 15, 20, 5452-5466 (2024).
 * 
 * The FSSH (Tully's fewest-switches surface hopping) dynamics is defined in the following article,
 * J. C. Tully J. Chem. Phys. 93, 1061-1071 (1990).
 * 
 * The NaF-FSSH dynamics is introduced in the supplementary material of the following article,
 * B. Wu, X. He and J. Liu J. Phys. Chem. Lett. 15, 2, 644-658 (2024).
 * 
 * The legal input is the same as that of FSSH dynamics. As this is a non-recommended method, this is a deprecated feature.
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
 * @brief defines the necessary information of a NaF-FSSH dynamics
 */
struct naffssh_dynamics {

    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear statesint initialActiveState;             // initial active state of NAFcv

};

/**
 * @brief allocates memory for a NaF-FSSH dynamics on host
 * 
 * @return void*    pointer to the allocated NaF-FSSH dynamics struct
 */
void* host_naffssh_dynamics_allocator();

/**
 * @brief parses a dynamics file and writes the corresponding information to a NaF-FSSH dynamics struct
 * 
 * @param[in] dynamics_file      path to the dynamics file
 * @param[in,out] setup          pointer to the setup struct
 * @param[out] dynamics          pointer to the NaF-FSSH dynamics struct
 * @param[in] flag_print         flag for printing the information. 0 for no printing, 1 for printing.
 */
void host_naffssh_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief deallocates a NaF-FSSH dynamics struct on host
 * 
 * @param[in] dynamics          pointer to the NaF-FSSH dynamics struct to be deallocated
 */
void host_naffssh_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a NaF-FSSH dynamics from source to destination on host
 * 
 * @param[in] dynamics_src      pointer to the source NaF-FSSH dynamics struct
 * @param[out] dynamics_dst      pointer to the destination NaF-FSSH dynamics struct
 */
void host_naffssh_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief allocates memory for a NaF-FSSH dynamics on device
 * 
 * @return void*    pointer to the allocated NaF-FSSH dynamics struct
 */
void* _DEVICE_FUNCTION(device_naffssh_dynamics_allocator)();

/**
 * @brief broadcasts the information of a NaF-FSSH dynamics from source to destination on device
 * 
 * @param[in] dynamics_src      pointer to the source NaF-FSSH dynamics struct
 * @param[out] dynamics_dst      pointer to the destination NaF-FSSH dynamics struct
 */
void _DEVICE_FUNCTION(device_naffssh_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief deallocates a NaF-FSSH dynamics struct on device
 * 
 * @param[in] dynamics          pointer to the NaF-FSSH dynamics struct to be deallocated
 */
void _DEVICE_FUNCTION(device_naffssh_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the NaF-FSSH dynamics on device
 * 
 * @param[in] dynamics              pointer to the NaF-FSSH dynamics struct
 * @param[in] setup                 pointer to the setup struct
 * @param[in] system                pointer to the system struct
 * @param[in,out] dynamical_variables   pointer to the dynamical variables struct
 * @param[in] nStep                 number of steps. 0 for initialization only
 * @return int                      flag for successful execution (0) or failure (non-zero)
 */
int _DEVICE_FUNCTION(device_naffssh_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_NAFFSSH_DYNAMICS_H_