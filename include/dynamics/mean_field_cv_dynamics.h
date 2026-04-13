#ifndef _HNAF_MEAN_FIELD_CV_DYNAMICS_H_
#define _HNAF_MEAN_FIELD_CV_DYNAMICS_H_

/**
 * @file mean_field_cv_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in mean-field cv dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in mean-field cv dynamics.
 * Note that this dynamics requires commutator variables to be defined & initialized.
 * 
 * The mean-field cv (mean-field with commutator variables) dynamics is defined in the following article,
 * X. He, B. Wu, Z. Gong and J. Liu J. Phys. Chem. A 125, 31, 6845-6863 (2021).
 * 
 * A legal input of the dynamics parser is like:
 * ```
RepresentationDynamics = <representation>
RepresentationElectronicDynamics = <representation>
Gamma = <gamma>
```
 *
 * `RepresentationDynamics` defines the representation of the dynamics and the nuclear force that is evaluated under.
 * It can be `diabatic` or `adiabatic`.
 * 
 * `RepresentationElectronicDynamics` defines the representation of the electronic evolution, i.e., which set of electronic coordinates are propagated.
 * It can be `diabatic` or `adiabatic`.
 * 
 * `Gamma` is a DEPRECATED double parameter and has NO effect on dynamics.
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
 * @brief defines the necessary information of a mean-field cv dynamics
 * 
 */
struct mean_field_cv_dynamics {
    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear states
    double gamma;                       // CPS gamma
};

/**
 * @brief Allocates memory for a mean-field cv dynamics on host.
 * 
 * @return void* Pointer to the allocated mean-field cv dynamics struct.
 */
void* host_mean_field_cv_dynamics_allocator();

/**
 * @brief Parses a dynamics file and writes the corresponding information to a mean-field cv dynamics struct.
 *
 * @param[in] dynamics_file     Path to the dynamics file.
 * @param[in,out] setup         Pointer to the setup struct.
 * @param[out] dynamics         Pointer to the mean-field cv dynamics struct.
 * @param[in] flag_print        Flag for printing the information. 0: no print; 1: print.
 * @return void
 */
void host_mean_field_cv_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief Deallocates a mean-field cv dynamics struct on host.
 *
 * @param[in] dynamics Pointer to the mean-field cv dynamics struct to be deallocated.
 * @return void
 */
void host_mean_field_cv_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief Broadcasts the information of a mean-field cv dynamics from source to destination on host.
 *
 * @param[in] dynamics_src      [I.] Pointer to the source mean-field cv dynamics struct.
 * @param[out] dynamics_dst     [.O] Pointer to the destination mean-field cv dynamics struct.
 * @return void
 */
void host_mean_field_cv_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief Allocates memory for a mean-field cv dynamics on device.
 *
 * @return void* Pointer to the allocated mean-field cv dynamics struct.
 */
void* _DEVICE_FUNCTION(device_mean_field_cv_dynamics_allocator)();

/**
 * @brief Broadcasts the information of a mean-field cv dynamics from source to destination on device.
 *
 * @param[in] dynamics_src      Pointer to the source mean-field cv dynamics struct.
 * @param[out] dynamics_dst     Pointer to the destination mean-field cv dynamics struct.
 * @return void
 */
void _DEVICE_FUNCTION(device_mean_field_cv_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief Deallocates a mean-field cv dynamics struct on device.
 *
 * @param[in] dynamics      Pointer to the mean-field cv dynamics struct to be deallocated.
 * @return void
 */
void _DEVICE_FUNCTION(device_mean_field_cv_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief Runs the mean-field cv dynamics on device.
 *
 * @param[in] dynamics              Pointer to the mean-field cv dynamics struct.
 * @param[in] setup                 Pointer to the setup struct.
 * @param[in] system                Pointer to the system struct.
 * @param[in,out] dynamical_variables Pointer to the dynamical variables struct [IO]
 * @param[in] nStep                 Number of steps, 0 for initialization only
 * @return int                      Status code. 0: success; non-zero: failure.
 */
int _DEVICE_FUNCTION(device_mean_field_cv_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_MEAN_FIELD_CV_DYNAMICS_H_