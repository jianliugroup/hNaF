#ifndef _HNAF_MEAN_FIELD_DYNAMICS_H_
#define _HNAF_MEAN_FIELD_DYNAMICS_H_

/**
 * @file mean_field_dynamics.h
 * @author Bingqi Li
 * @brief defines the struct and functions in mean-field dynamics
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file defines the struct and functions in mean-field dynamics.
 * 
 * The mean-field dynamics is defined not later than this citation,
 * J. B. Delos, W. R. Thorson and S. K. Knudson Phys. Rev. A, 6, 2, 709-720 (1972).
 * 
 * A legal input of the dynamics parser is like:
 * ```
RepresentationDynamics = <representation>
RepresentationElectronicDynamics = <representation>
Gamma = ("Z = 0, H = 1/2, W = gamma_W, T = 1/3")
```
 *
 * `RepresentationDynamics` defines the representation of the dynamics and the nuclear force that is evaluated under.
 * It can be `diabatic` or `adiabatic`.
 * 
 * `RepresentationElectronicDynamics` defines the representation of the electronic evolution, i.e., which set of electronic coordinates are propagated.
 * It can be `diabatic` or `adiabatic`.
 * 
 * `Gamma` is of the radius of the constraint coordinate-momentum phase space of the electronic DOFs. 0 is for Ehrenfest dynamics (and the common way of calculating the density matrix (for dynamics and force evaluation), which is \f(\rho_{ij}=c_ic_j^*=\frac{1}{2}g_ig_j^*\f). For non-zero `Gamma`, the density matrix for force evaluation is calculated as \f(\rho_{ij}=\frac{1}{2}g_ig_j^*-\gamma\delta_{ij}\f).
 * The symmetric case \f(\gamma_W = \frac{\sqrt{F+1}-1}{F}\f) is the so-called Wigner case.
 * The value of `Gamma` should be in \f((-1/F,+\infty]\f).
 * For Ehrenfest dynamics, the single-point eic is used with dynamics gamma = 0.0.
 * For eCMM dynamics, the spherical eic together with meyer-miller tcf is used, and the gammas should be identical.
 * For a complete review on time-correlation function theory and the selection of gamma, we recommend readers to
 * Y. Shang, X. Cheng and J. Liu, Fundam. Res. (2025, in press).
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
 * @brief defines the necessary information of a mean-field dynamics
 */
struct mean_field_dynamics {
    int representation;                 // representation
    int electronicRepresentation;      // representation for electronic evolution
    int nF;                             // number of electronic states
    int nN;                             // number of nuclear states
    double gamma;                       // CPS gamma
};

/**
 * @brief allocates memory for a mean-field dynamics on host
 * 
 * @return void*    pointer to the allocated mean-field dynamics struct
 */
void* host_mean_field_dynamics_allocator();

/**
 * @brief parses a dynamics file and writes the corresponding information to a mean-field dynamics struct
 * 
 * @param[in] dynamics_file     path to the dynamics file
 * @param[in,out] setup         pointer to the setup struct
 * @param[out] dynamics         pointer to the mean-field dynamics struct
 * @param[in] flag_print        flag for printing the information. 0: no print; 1: print
 */
void host_mean_field_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
);

/**
 * @brief deallocates a mean-field dynamics struct on host
 * 
 * @param[in] dynamics          pointer to the mean-field dynamics struct to be deallocated
 */
void host_mean_field_dynamics_deallocator(
    void* dynamics
);

/**
 * @brief broadcasts the information of a mean-field dynamics from source to destination on host
 * 
 * @param[in] dynamics_src      pointer to the source mean-field dynamics struct
 * @param[out] dynamics_dst     pointer to the destination mean-field dynamics struct
 */
void host_mean_field_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief allocates memory for a mean-field dynamics on device
 * 
 * @return void*    pointer to the allocated mean-field dynamics struct
 */
void* _DEVICE_FUNCTION(device_mean_field_dynamics_allocator)();

/**
 * @brief broadcasts the information of a mean-field dynamics from source to destination on device
 * 
 * @param[in] dynamics_src      pointer to the source mean-field dynamics struct
 * @param[out] dynamics_dst     pointer to the destination mean-field dynamics struct
 */
void _DEVICE_FUNCTION(device_mean_field_dynamics_broadcaster)(
    void* dynamics_src,
    void* dynamics_dst
);

/**
 * @brief deallocates a mean-field dynamics struct on device
 * 
 * @param[in] dynamics          pointer to the mean-field dynamics struct to be deallocated
 */
void _DEVICE_FUNCTION(device_mean_field_dynamics_deallocator)(
    void* dynamics
);

/**
 * @brief runs the mean-field dynamics on device
 * 
 * @param[in] dynamics              pointer to the mean-field dynamics struct
 * @param[in] setup                 pointer to the setup struct
 * @param[in] system                pointer to the system struct
 * @param[in,out] dynamical_variables   pointer to the dynamical variables struct
 * @param[in] nStep                 number of steps, 0 for initialization only
 * @return int                      0: success; non-zero: failure
 */
int _DEVICE_FUNCTION(device_mean_field_dynamics_run) (
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
);

#endif // _HNAF_MEAN_FIELD_DYNAMICS_H_