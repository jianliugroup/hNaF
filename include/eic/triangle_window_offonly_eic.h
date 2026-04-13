#ifndef _HNAF_TRIANGLE_WINDOW_OFFONLY_EIC_H_
#define _HNAF_TRIANGLE_WINDOW_OFFONLY_EIC_H_

/**
 * @file triangle_window_offonly_eic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the struct and functions in the triangle-window electronic initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * Merged from DCC5
 * This file declares the struct and functions in the triangle-window electronic initial condition.
 * 
 * A legal input eic file should be formatted as follows:
 *```
RepresentationInitialCondition = <representation>
Density_matrix_mode = <density_matrix_mode>
...
```
 * where <representation> can be diabatic or adiabatic, indicating the representation of the initial condition; <density_matrix_mode> can be `density matrix` only with 2*F*F entries of "... <Re rho_{ij}> <Im rho_{ij}> ...".
 * The `triangle_window_offonly_eic` is combined with `triangle_window_offonly_tcf` and this results in the `TW`-correlation function.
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
 * @brief defines the necessary information of a triangle-window eic
 * 
 */
struct triangle_window_offonly_eic {

    int representation;                 // representation
    int nF;                             // number of electronic states
    dcmplx* initialDensityMatrix;       // nF * nF. initial density matrix
    int initialState;                   // initial state

};

/**
 * @brief allocates memory for a triangle-window eic on host
 * 
 * @return void*    pointer to the allocated triangle-window eic struct
 */
void* host_triangle_window_offonly_eic_allocator();

/**
 * @brief parses an eic file and writes the corresponding information to a triangle-window eic struct
 * 
 * @param[in]  eic_file       path to the eic file
 * @param[in,out]  setup          pointer to the setup struct
 * @param[out]  eic       pointer to the triangle-window eic struct
 * @param[in]  flagPrint     flag for printing the output. 0 for no printing, 1 for printing
 */
void host_triangle_window_offonly_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flagPrint
);

/**
 * @brief deallocates a triangle-window eic struct on host
 * 
 * @param[in]  eic            pointer to the triangle-window eic struct to be deallocated
 */
void host_triangle_window_offonly_eic_deallocator(
    void* eic
);

/**
 * @brief broadcasts the information of a triangle-window eic struct from source to destination, called on the host side
 * 
 * @param[in]  eic_src  pointer to the source triangle-window eic struct
 * @param[out]  eic_dst  pointer to the destination triangle-window eic struct 
 */
void host_triangle_window_offonly_eic_broadcaster(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief allocates memory for a triangle-window eic on device
 * 
 * @return void*    pointer to the allocated triangle-window eic struct
 */
void* _DEVICE_FUNCTION(device_triangle_window_offonly_eic_allocator)();

/**
 * @brief broadcasts the information of a triangle-window eic struct from source to destination, called on the device side
 * 
 * @param[in]  eic_src  pointer to the source triangle-window eic struct
 * @param[out]  eic_dst  pointer to the destination triangle-window eic struct 
 */
void _DEVICE_FUNCTION(device_triangle_window_offonly_eic_broadcaster)(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief deallocates a triangle-window eic struct on device
 * 
 * @param[in]  eic            pointer to the triangle-window eic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_triangle_window_offonly_eic_deallocator)(
    void* eic
);

/**
 * @brief initializes the triangle-window eic to dynamical_variables according to eic on device
 * 
 * @param[in]  eic        pointer to the triangle-window eic struct
 * @param[in]  dynamical_variables    pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_triangle_window_offonly_eic_initializer)(
    void* eic,
    void* dynamical_variables
);

#endif // _HNAF_TRIANGLE_WINDOW_OFFONLY_EIC_H_