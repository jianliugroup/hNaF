#ifndef _HNAF_NAFCV_DYNAMICS_H_
#define _HNAF_NAFCV_DYNAMICS_H_

/**
 * @file nafcv_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in NaF-cv dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in NaF dynamics.
 * 
 * The NaF (nonadiabatic field) dynamics is introduced in the following articles,
 * B. Wu, X. He and J. Liu J. Phys. Chem. Lett. 15, 2, 644-658 (2024).
 * X. He, X. Cheng, B. Wu and J. Liu J. Phys. Chem. lett. 15, 20, 5452-5466 (2024).
 * 
 * The cv (commutator variables) technique is defined in the following article,
 * X. He, B. Wu, Z. Gong and J. Liu J. Phys. Chem. A 125, 31, 6845-6863 (2021).
 * 
 * A legal input should be like this:
 * ```
RepresentationDynamics = <Representation>
RepresentationElectronicDynamics = <Representation>
Gamma = <Gamma>
Diabatic_constant_couplings = <true or false>
```
 * Here, the <Representation> of `RepresentationDynamics` can be "adiabatic" or "nonadc-adiabatic", determining how forces on nuclei are calculated. The `nonadc-adiabatic` option is based on a diabatic representation via a unitary transformation and is valid only under a diabatic representation is defined. The results are the same.
 *
 * The <Representation> of `RepresentationElectronicDynamics` can be "adiabatic" or "diabatic", determining how electronic wavefunction is propagated.
 *
 * The `Gamma` parameter is a deprecated double and has no effect in this dynamics.
 *
 * The 'Diabatic_constant_couplings' option is a boolean value (true or false) to switch on/off skipping calculating the off-diagonal matrix elements of the derivatives of diabatic potential energy matrix. It is recommended to set it to true when the diabatic couplings are nearly constant, as it can significantly speed up our simulation. Otherwise, it should be set to false.
 * 
 * Note that the cv (commutator variables) technique is used to represent the electronic DOFs in this dynamics. This dynamics require cv variables to be initialized.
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
 * @brief defines the necessary information of a NaF-cv dynamics
 */
struct nafcv_dynamics {
    
    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear states
    double gamma;                       // CPS gamma
    // int switchMultiscale;               // switch for multi-scale dynamics
    int switchDiabConstCp;
    
};

/**
 * @brief allocates memory for a NaF-cv dynamics on host
 * 
 * @return void*    pointer to the allocated NaF-cv dynamics struct
 */
void* host_nafcv_dynamics_allocator();

/**
 * @brief parses a dynamics file and writes the corresponding information to a NaF-cv dynamics struct
 * 
 * @param[in] dynamics_file     path to the dynamics file
 * @param[in,out] setup         pointer to the setup struct
 * @param[out] dynamics         pointer to the NaF-cv dynamics struct
 * @param[in] flag_print        flag for printing the information. 0 for no printing, 1 for printing.
 */
void host_nafcv_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief deallocates a NaF-cv dynamics struct on host
 * 
 * @param[in] dynamics          pointer to the NaF-cv dynamics struct to be deallocated
 */
void host_nafcv_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a NaF-cv dynamics from source to destination on host
 * 
 * @param[in] dynamics_src      pointer to the source NaF-cv dynamics struct
 * @param[out] dynamics_dst      pointer to the destination NaF-cv dynamics struct
 */
void host_nafcv_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief allocates memory for a NaF-cv dynamics on device
 * 
 * @return void*    pointer to the allocated NaF-cv dynamics struct
 */
void* _DEVICE_FUNCTION(device_nafcv_dynamics_allocator)();

/**
 * @brief broadcasts the information of a NaF-cv dynamics from source to destination on device
 * 
 * @param[in] dynamics_src      pointer to the source NaF-cv dynamics struct
 * @param[out] dynamics_dst      pointer to the destination NaF-cv dynamics struct
 */
void _DEVICE_FUNCTION(device_nafcv_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief deallocates a NaF-cv dynamics struct on device
 * 
 * @param[in] dynamics          pointer to the NaF-cv dynamics struct to be deallocated
 */
void _DEVICE_FUNCTION(device_nafcv_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the NaF-cv dynamics on device
 * 
 * @param[in] dynamics              pointer to the NaF-cv dynamics struct
 * @param[in] setup                 pointer to the setup struct
 * @param[in] system                pointer to the system struct
 * @param[in,out] dynamical_variables   pointer to the dynamical variables struct
 * @param[in] nStep                 number of steps. 0 for initialization only
 * 
 * @return int     0 for success, other values for failure
 */
int _DEVICE_FUNCTION(device_nafcv_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_NAFCV_DYNAMICS_H_