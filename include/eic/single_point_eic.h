#ifndef _HNAF_SINGLE_POINT_EIC_H_
#define _HNAF_SINGLE_POINT_EIC_H_

/**
 * @file single_point_eic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the struct and functions in the single-point electronic initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions in the single-point electronic initial condition.
 * The single-point electronic initial condition sets the initial electronic coordinates to be the same for all trajectories.
 * The format of the single-point eic file is as follows:
 * ```
RepresentationInitialCondition = <representation>
Density_matrix_mode = <density_matrix_mode>
...
```
 * where `<representation>` can be `diabatic` or `adiabatic`, and `<density_matrix_mode>` can be `single_state` or `density_matrix` (not supported yet).
 * If `<density_matrix_mode>` is `single_state`, an additional line is required:
 *```
Initial_state = <initial_state>
```
 * where `<initial_state>` is an integer indicating the initial electronic state (0-indexed).
 * Also note that the initial weight in the TCF of the meyer-miller case is calculated, which is a feature that will be deprecated.
 * The `single_point_eic` is combined with `ehrenfest_tcf` with Ehrenfest dynamics, or with `ehrenfest_count_tcf` with FSSH dynamics normally.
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
 * @brief defines the necessary information of a single-point eic
 * 
 */
struct single_point_eic {

    int representation;                 // representation
    int nF;                             // number of electronic states
    int initialState;                   // initial state
    
    dcmplx* initialDensityMatrix;       // nF * nF. initial density matrix
    double gamma;                          // gamma

};

/**
 * @brief allocates memory for a single-point eic on host
 * 
 * @return void*    pointer to the allocated single-point eic struct
 */
void* host_single_point_eic_allocator();

/**
 * @brief parses an eic file and writes the corresponding information to a single-point eic struct
 * 
 * @param[in]  eic_file       path to the eic file
 * @param[in,out]  setup          pointer to the setup struct
 * @param[out]  eic       pointer to the single-point eic struct
 * @param[in] flag_print       flag for printing the output. 0 for no printing, 1 for printing
 */
void host_single_point_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
);

/**
 * @brief deallocates a single-point eic struct on host
 * 
 * @param[in]  eic            pointer to the single-point eic struct to be deallocated
 */
void host_single_point_eic_deallocator(
    void* eic
);

/**
 * @brief broadcasts the information of a single-point eic struct from source to destination, called on the host side
 * 
 * @param[in]  eic_src  pointer to the source single-point eic struct
 * @param[out]  eic_dst  pointer to the destination single-point eic struct 
 */
void host_single_point_eic_broadcaster(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief allocates memory for a single-point eic on device
 * 
 * @return void*    pointer to the allocated single-point eic struct
 */
void* _DEVICE_FUNCTION(device_single_point_eic_allocator)();

/**
 * @brief broadcasts the information of a single-point eic struct from source to destination, called on the device side
 * 
 * @param[in]  eic_src  pointer to the source single-point eic struct
 * @param[out]  eic_dst  pointer to the destination single-point eic struct 
 */
void _DEVICE_FUNCTION(device_single_point_eic_broadcaster)(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief deallocates a single-point eic struct on device
 * 
 * @param[in]  eic            pointer to the single-point eic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_single_point_eic_deallocator)(
    void* eic
);

/**
 * @brief initializes the single-point eic to dynamical_variables according to eic on device
 * 
 * @param[in]  eic        pointer to the single-point eic struct
 * @param[in]  dynamical_variables    pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_single_point_eic_initializer)(
    void* eic,
    void* dynamical_variables
);

#endif // _HNAF_SINGLE_POINT_EIC_H_