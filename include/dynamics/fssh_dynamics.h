#ifndef _HNAF_FSSH_DYNAMICS_H_
#define _HNAF_FSSH_DYNAMICS_H_

/**
 * @file fssh_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in FSSH dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in FSSH dynamics.
 * 
 * The FSSH (Tully's fewest-switches surface hopping) dynamics is defined in the following article,
 * J. C. Tully J. Chem. Phys. 93, 1061-1071 (1990).
 * 
 * There are two things worth noting:
 * 1. In the original FSSH algorithm, there is NO momentum reflection after a frustrated hop.
 * 2. We employ the hopping probability according to the original FSSH algorithm.
 * We refer the following article as the procedure in hNaF is the very same as theirs,
 * J. Peng, Y. Xie, D. Hu, L. Du and Z. Lan, Acta Phys.-Chim. Sinica 35, 1, 28-48 (2019).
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
 * @brief defines the necessary information of a FSSH dynamics
 */
struct fssh_dynamics {

    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear statesint initialActiveState;             // initial active state of NAFcv

};

/**
 * @brief Allocates memory for a FSSH dynamics on host
 * 
 * @return Pointer to the allocated FSSH dynamics struct
 */
void* host_fssh_dynamics_allocator();

/**
 * @brief Parses a dynamics file and writes the corresponding information to a FSSH dynamics struct.
 * 
 * @param[in] dynamics_file     Path to the dynamics file.
 * @param[in,out] setup         Pointer to the setup struct.
 * @param[out] dynamics         Pointer to the FSSH dynamics struct.
 * @param[in] flag_print        Flag for printing the information. 0 for no printing, 1 for printing.
 * @return void
 */
void host_fssh_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief deallocates a FSSH dynamics struct on host
 * 
 * @param[in] dynamics   Pointer to the FSSH dynamics struct to be deallocated.
 * @return void
 */
void host_fssh_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a FSSH dynamics from source to destination on host
 * 
 * @param[in] dynamics_src   Pointer to the source FSSH dynamics struct.
 * @param[out] dynamics_dst   Pointer to the destination FSSH dynamics struct.
 * @return void
 */
void host_fssh_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief Allocates memory for a FSSH dynamics on device
 * 
 * @return void* pointer to the allocated FSSH dynamics struct
 */
void* _DEVICE_FUNCTION(device_fssh_dynamics_allocator)();
/**
 * @brief broadcasts the information of a FSSH dynamics from source to destination on device
 * 
 * @param[in] dynamics_src   Pointer to the source FSSH dynamics struct.
 * @param[out] dynamics_dst   Pointer to the destination FSSH dynamics struct.
 * @return void
 */
void _DEVICE_FUNCTION(device_fssh_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief Deallocates a FSSH dynamics struct on device
 * 
 * @param[in] dynamics          Pointer to the FSSH dynamics struct to be deallocated
 */
void _DEVICE_FUNCTION(device_fssh_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the FSSH dynamics on device
 * 
 * @param[in] dynamics              Pointer to the FSSH dynamics struct
 * @param[in] setup                 Pointer to the setup struct
 * @param[in] system                Pointer to the system struct
 * @param[in,out] dynamical_variables   Pointer to the dynamical variables struct
 * @param[in] nStep                 Number of steps, 0 for initialization only
 * @return int                      Status code. 0 for success, non-zero for failure
 */
int _DEVICE_FUNCTION(device_fssh_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_FSSH_DYNAMICS_H_