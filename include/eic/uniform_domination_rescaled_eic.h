#ifndef _HNAF_UNIFORM_DOMINATION_RESCALED_EIC_H_
#define _HNAF_UNIFORM_DOMINATION_RESCALED_EIC_H_

/**
 * @file uniform_domination_rescaled_eic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the struct and functions in the rescaled uniform-on-the-domination electronic initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions in the rescaled uniform-on-the-domination electronic initial condition.
 * 
 * A legal input eic file should be formatted as follows:
 * ```
RepresentationInitialCondition = <representation>
Gamma = ("W" as (sqrt(nF+1)-1)/nF)
Density_matrix_mode = <density_matrix_mode>
Initial_state = <initial_state>
```
 * where <representation> can be diabatic or adiabatic, indicating the representation of the initial condition; <gamma> is a double number; <density_matrix_mode> can be single_state only. If <density_matrix_mode> is single_state, an additional line should be provided:
 * ```
Initial_state = <initial_state>
```
 * With gamma to be \f(\gamma_W\f) and the `hill_window_tcf` is used, the Hill Window TCF on the constraint phase space representation is constructed.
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
 * @brief defines the necessary information of a rescaled uniform-on-the-domination eic
 * 
 */
struct uniform_domination_rescaled_eic {

    int representation;                 // representation
    int nF;                             // number of electronic states
    dcmplx* initialDensityMatrix;       // nF * nF. initial density matrix
    int initialState;                   // initial state
    double gamma;                       // gamma

};

/**
 * @brief allocates memory for a uniform_domination_rescaled eic on host
 * 
 * @return void*    pointer to the allocated uniform_domination_rescaled eic struct
 */
void* host_uniform_domination_rescaled_eic_allocator();

/**
 * @brief parses an eic file and writes the corresponding information to a uniform_domination_rescaled eic struct
 * 
 * @param[in]  eic_file       path to the eic file
 * @param[in,out]  setup          pointer to the setup struct
 * @param[out]  eic       pointer to the uniform_domination_rescaled eic struct
 * @param[in] flag_print     flag for printing the output. 0 for no printing, 1 for printing
 */
void host_uniform_domination_rescaled_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
);

/**
 * @brief deallocates a uniform_domination_rescaled eic struct on host
 * 
 * @param[in]  eic            pointer to the uniform_domination_rescaled eic struct to be deallocated
 */
void host_uniform_domination_rescaled_eic_deallocator(
    void* eic
);

/**
 * @brief broadcasts the information of a uniform_domination_rescaled eic struct from source to destination, called on the host side
 * 
 * @param[in]  eic_src  pointer to the source uniform_domination_rescaled eic struct
 * @param[out]  eic_dst  pointer to the destination uniform_domination_rescaled eic struct 
 */
void host_uniform_domination_rescaled_eic_broadcaster(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief allocates memory for a uniform_domination_rescaled eic on device
 * 
 * @return void*    pointer to the allocated uniform_domination_rescaled eic struct
 */
void* _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_allocator)();

/**
 * @brief broadcasts the information of a uniform_domination_rescaled eic struct from source to destination, called on the device side
 * 
 * @param[in]  eic_src  pointer to the source uniform_domination_rescaled eic struct
 * @param[out]  eic_dst  pointer to the destination uniform_domination_rescaled eic struct 
 */
void _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_broadcaster)(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief deallocates a uniform_domination_rescaled eic struct on device
 * 
 * @param[in]  eic            pointer to the uniform_domination_rescaled eic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_deallocator)(
    void* eic
);

/**
 * @brief initializes the uniform_domination_rescaled eic to dynamical_variables according to eic on device
 * 
 * @param[in]  eic        pointer to the uniform_domination_rescaled eic struct
 * @param[in]  dynamical_variables    pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_initializer)(
    void* eic,
    void* dynamical_variables
);

#endif // _HNAF_UNIFORM_DOMINATION_RESCALED_EIC_H_