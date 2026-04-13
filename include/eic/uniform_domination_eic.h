#ifndef _HNAF_UNIFORM_DOMINATION_EIC_H_
#define _HNAF_UNIFORM_DOMINATION_EIC_H_

/**
 * @file uniform_domination_eic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the struct and functions in the uniform-on-the-domination electronic initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions in the uniform-on-the-domination electronic initial condition.
 * 
 * A legal input eic file should be formatted as follows:
 *```
RepresentationInitialCondition = <representation>
Density_matrix_mode = <density_matrix_mode>
...
```
 * where <representation> can be diabatic or adiabatic, indicating the representation of the initial condition; <density_matrix_mode> can be single_state only. If <density_matrix_mode> is single_state, an additional line should be provided:
 * ```
Initial_state = <initial_state>
```
 * where <initial_state> is the index of the initial state (0-based).
 * The `uniform_domination_eic` is combined with a `runeson_manolopoulos_tcf` in the `MS-MASH` dynamics. Also with it one can formulate a TCF on the constraint phase space representation.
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
 * @brief defines the necessary information of a uniform-domination eic
 * 
 */
struct uniform_domination_eic {

    int representation;                 // representation
    int nF;                             // number of electronic states
    dcmplx* initialDensityMatrix;       // nF * nF. initial density matrix
    int initialState;                   // initial state
    // double gamma;    // NOTE gamma in this initial condition always stands for 0.0

};

/**
 * @brief allocates memory for a uniform-domination eic on host
 * 
 * @return void*    pointer to the allocated uniform-domination eic struct
 */
void* host_uniform_domination_eic_allocator();

/**
 * @brief parses an eic file and writes the corresponding information to a uniform-domination eic struct
 * 
 * @param[in]  eic_file       path to the eic file
 * @param[in,out]  setup          pointer to the setup struct
 * @param[out]  eic       pointer to the uniform-domination eic struct
 * @param[in]  flag_print     flag for printing the output. 0 for no printing, 1 for printing
 */
void host_uniform_domination_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
);

/**
 * @brief deallocates a uniform-domination eic struct on host
 * 
 * @param[in]  eic            pointer to the uniform-domination eic struct to be deallocated
 */
void host_uniform_domination_eic_deallocator(
    void* eic
);

/**
 * @brief broadcasts the information of a uniform-domination eic struct from source to destination, called on the host side
 * 
 * @param[in]  eic_src  pointer to the source uniform-domination eic struct
 * @param[out]  eic_dst  pointer to the destination uniform-domination eic struct 
 */
void host_uniform_domination_eic_broadcaster(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief allocates memory for a uniform-domination eic on device
 * 
 * @return void*    pointer to the allocated uniform-domination eic struct
 */
void* _DEVICE_FUNCTION(device_uniform_domination_eic_allocator)();

/**
 * @brief broadcasts the information of a uniform-domination eic struct from source to destination, called on the device side
 * 
 * @param[in]  eic_src  pointer to the source uniform-domination eic struct
 * @param[out]  eic_dst  pointer to the destination uniform-domination eic struct 
 */
void _DEVICE_FUNCTION(device_uniform_domination_eic_broadcaster)(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief deallocates a uniform-domination eic struct on device
 * 
 * @param[in]  eic            pointer to the uniform-domination eic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_uniform_domination_eic_deallocator)(
    void* eic
);

/**
 * @brief initializes the uniform-domination eic to dynamical_variables according to eic on device
 * 
 * @param[in]  eic        pointer to the uniform-domination eic struct
 * @param[in]  dynamical_variables    pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_uniform_domination_eic_initializer)(
    void* eic,
    void* dynamical_variables
);

#endif // _HNAF_UNIFORM_DOMINATION_EIC_H_