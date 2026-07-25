#ifndef _HNAF_STIEFEL_EIC_H_
#define _HNAF_STIEFEL_EIC_H_

/**
 * @file stiefel_eic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the struct and functions in the stiefel mfld. electronic initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions in the stiefel electronic initial condition.
 * The stiefel electronic initial condition is just like the spherical electronic initial condition with a constraint on norm, but this also introduces auxiliary commutator variables to enhance the branching nature of nonadiabatic dynamics.
 * A legal input should be in the following format:
 * ```
RepresentationInitialCondition = <representation>
Gamma = ("H" or "W", with the first as 1/2, and the second as (sqrt(nF+1)-1)/nF)
Density_matrix_mode = <density_matrix_mode>
...
 * RepresentationInitialCondition can be diabatic or adiabatic, indicating the representation of the initial condition; <gamma> is a double number, indicating the gamma parameter in the stiefel initial condition; <density_matrix_mode> can be single_state only. If <density_matrix_mode> is single_state, an additional line should be provided:
 *```
Initial_state = <initial_state>
```
 * where <initial_state> is the index of the initial state (0-based).
 * Also note that the initial weight in the TCF of the meyer-miller case is calculated, which is a feature that will be deprecated.
 * The `stiefel_eic` is combined with `meyer_miller_tcf` normally.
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
 * @brief defines the necessary information of a stiefel eic
 * 
 */
struct stiefel_eic {

    int representation;                 // representation
    int nF;                             // number of electronic states
    int initialState;                   // initial state
    
    dcmplx* initialDensityMatrix;       // nF * nF. initial density matrix
    double gamma;                          // gamma

};

/**
 * @brief allocates memory for a stiefel eic on host
 * 
 * @return void*    pointer to the allocated stiefel eic struct
 */
void* host_stiefel_eic_allocator();

/**
 * @brief parses an eic file and writes the corresponding information to a stiefel eic struct
 * 
 * @param[in]  eic_file       path to the eic file
 * @param[in,out]  setup          pointer to the setup struct
 * @param[out]  eic       pointer to the stiefel eic struct
 * @param[in]  flag_print     flag for printing the output. 0 for no printing, 1 for printing
 */
void host_stiefel_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
);

/**
 * @brief deallocates a stiefel eic struct on host
 * 
 * @param[in]  eic            pointer to the stiefel eic struct to be deallocated
 */
void host_stiefel_eic_deallocator(
    void* eic
);

/**
 * @brief broadcasts the information of a stiefel eic struct from source to destination, called on the host side
 * 
 * @param[in]  eic_src  pointer to the source stiefel eic struct
 * @param[out]  eic_dst  pointer to the destination stiefel eic struct 
 */
void host_stiefel_eic_broadcaster(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief allocates memory for a stiefel eic on device
 * 
 * @return void*    pointer to the allocated stiefel eic struct
 */
void* _DEVICE_FUNCTION(device_stiefel_eic_allocator)();

/**
 * @brief broadcasts the information of a stiefel eic struct from source to destination, called on the device side
 * 
 * @param[in]  eic_src  pointer to the source stiefel eic struct
 * @param[out]  eic_dst  pointer to the destination stiefel eic struct 
 */
void _DEVICE_FUNCTION(device_stiefel_eic_broadcaster)(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief deallocates a stiefel eic struct on device
 * 
 * @param[in]  eic            pointer to the stiefel eic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_stiefel_eic_deallocator)(
    void* eic
);

/**
 * @brief initializes the stiefel eic to dynamical_variables according to eic on device
 * 
 * @param[in]  eic        pointer to the stiefel eic struct
 * @param[in]  dynamical_variables    pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_stiefel_eic_initializer)(
    void* eic,
    void* dynamical_variables
);

#endif // _HNAF_STIEFEL_EIC_H_