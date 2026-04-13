#ifndef _HNAF_FROM_FILE_EIC_H_
#define _HNAF_FROM_FILE_EIC_H_

/**
 * @file from_file_eic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the struct and functions in the from-file electronic initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions in the from-file electronic initial condition.
 * The from-file electronic initial condition reads the initial electronic coordinates from a file, where different trajectories have different initial conditions.
 * The format of the from-file eic file is as follows:
 *```
RepresentationInitialCondition = <representation>
File = <file>
Density_matrix_mode = <density_matrix_mode>
...
```
 * where <representation> is the representation of the initial condition, which can be "adiabatic" or "diabatic", <file> is the path to the binary file containing the initial conditions, and <density_matrix_mode> is the mode of the initial density matrix, which can be "single_state" or "density_matrix" (currently not supported).
 * If <density_matrix_mode> is "single_state", the initial state is specified by the line:
 *```
Initial_state = <initial_state>
```
 * where <initial_state> is the index of the initial state (0-based).
 * 
 * The binary file specified by <file> contains the initial conditions in the following order:
 * (The real and imaginary parts of state 0, trajectory 0), (The real and imaginary parts of state 1, trajectory 0), ..., (The real and imaginary parts of state nF-1, trajectory 0),
 * (The real and imaginary parts of state 0, trajectory 1), (The real and imaginary parts of state 1, trajectory 1), ..., (The real and imaginary parts of state nF-1, trajectory 1), ...
 * where nF is the number of electronic states, and each real or imaginary part is stored as a double precision floating point number (8 bytes).
 * The total number of initial conditions in the binary file should be equal to (number of devices per host) * (number of initial conditions per batch) * (number of batches) * nF * 2.
 * Also note that the initial weight in the TCF of the meyer-miller case is calculated, which is a feature that will be deprecated.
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
 * @brief defines the necessary information of a from-file eic
 * 
 */
struct from_file_eic {

    int representation;                 // representation
    int nF;                             // number of electronic states
    
    int ndph;                           // number of device per host
    int nicpb;                          // number of initial conditions per batch
    double* icList;                     // array of initial conditions of (number of devices per host)*nicpb*nN

    dcmplx* initialDensityMatrix;       // nF * nF. initial density matrix
};

/**
 * @brief allocates memory for a from-file eic on host
 * 
 * @return void*    pointer to the allocated from-file eic struct
 */
void* host_from_file_eic_allocator();

/**
 * @brief parses an eic file and writes the corresponding information to a from-file eic struct
 * 
 * @param[in] eic_file      path to the eic file
 * @param[in,out] setup         pointer to the setup struct
 * @param[out] eic      pointer to the from-file eic struct
 * @param[in] flag_print     flag for printing the output. 0 for no printing, 1 for printing.
 */
void host_from_file_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
);

/**
 * @brief deallocates a from-file eic struct on host
 * 
 * @param[in] eic           pointer to the from-file eic struct to be deallocated
 */
void host_from_file_eic_deallocator(
    void* eic
);

/**
 * @brief broadcasts the information of a from-file eic struct from source to destination, called on the host side
 * 
 * @param[in] eic_src  pointer to the source from-file eic struct
 * @param[out] eic_dst pointer to the destination from-file eic struct 
 */
void host_from_file_eic_broadcaster(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief allocates memory for a from-file eic on device
 * 
 * @return void*    pointer to the allocated from-file eic struct
 */
void* _DEVICE_FUNCTION(device_from_file_eic_allocator)();

/**
 * @brief broadcasts the information of a from-file eic struct from source to destination, called on the device side
 * 
 * @param[in] eic_src pointer to the source from-file eic struct
 * @param[out] eic_dst pointer to the destination from-file eic struct
 */
void _DEVICE_FUNCTION(device_from_file_eic_broadcaster)(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief deallocates a from-file eic struct on device
 * 
 * @param[in] eic           pointer to the from-file eic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_from_file_eic_deallocator)(
    void* eic
);

/**
 * @brief initializes the from-file eic to dynamical_variables according to eic on device
 * 
 * @param[in] eic       pointer to the from-file eic struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_from_file_eic_initializer)(
    void* eic,
    void* dynamical_variables
);

#endif // _HNAF_FROM_FILE_EIC_H_