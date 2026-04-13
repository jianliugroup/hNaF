#ifndef _HNAF_FROM_FILE_NIC_H_
#define _HNAF_FROM_FILE_NIC_H_

/**
 * @file from_file_nic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the functions in single-point nuclear initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the data struct and functions for the single-point nuclear initial condition (nic).
 * The single-point nic reads the initial positions and momenta of the nuclear degrees of freedom from a user-provided file.
 * A legal input nic file should contain the following information:
 *```
File = <file>
```
 * <file> is the path to the binary file containing the initial conditions.
 * The binary file specified by <file> contains the initial conditions in the following order:
 * (X1, X2, ..., XnN, P1, P2, ..., PnN) for trajectory 0, (X1, X2, ..., XnN, P1, P2, ..., PnN) for trajectory 1, ..., (X1, X2, ..., XnN, P1, P2, ..., PnN) for trajectory (number of devices per host)*nicpb*nbatch - 1,
 * where nN is the number of nuclear modes, and each X or P is stored as a double precision floating point number (8 bytes).
 * The total number of initial conditions in the binary file should be equal to (number of devices per host) * (number of initial conditions per batch) * (number of batches) * nN * 2.
 * 
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <memory.h>
#include <string.h>
#include <complex.h>

#include "../util/util_simple.h"

/**
 * @brief defines the necessary information of a single-point nic
 * 
 */
struct from_file_nic {
    
    // X = GRN / sqrtAlpha / sqrtQcf + x0
    // P = GRN * sqrtAlpha / sqrtQcf + p0

    int nN;                                     // number of modes
    int ndph;                                   // number of dph
    int nicpb;                                  // number of initial conditions per batch
    double* icList;                             // array of initial conditions of (number of devices per host)*nicpb*nN

};

/**
 * @brief allocates memory for a single-point nic on host
 * 
 * @return void*    pointer to the allocated single-point nic struct
 */
void* host_from_file_nic_allocator();
/**
 * @brief parses a nic file and writes the corresponding information to a single-point nic struct
 * 
 * @param[in] nic_file      path to the nic file
 * @param[in] setup         pointer to the setup struct
 * @param[in] system        pointer to the system struct
 * @param[out] nic           pointer to the nic struct
 * @param[in] flag_print     flag for printing outputs. 0 for no printing, 1 for printing.
 */
void host_from_file_nic_parser(
    char* nic_file,
    void* setup,
    void* system,
    void* nic,
    int flag_print
);

/**
 * @brief deallocates a single-point nic struct on host
 * 
 * @param[in] nic           pointer to the single-point nic struct to be deallocated
 */
void host_from_file_nic_deallocator(
    void* nic
);

/**
 * @brief broadcasts the information of a single-point nic struct from source to destination, called on the host side
 * 
 * @param[in] nic_src    pointer to the source single-point nic struct
 * @param[out] nic_dst    pointer to the destination single-point nic struct
 */
void host_from_file_nic_broadcaster(
    void* nic_src,
    void* nic_dst
);

/**
 * @brief allocates memory for a single-point nic on device
 * 
 * @return void*    pointer to the allocated single-point nic struct
 */
void* _DEVICE_FUNCTION(device_from_file_nic_allocator)();

/**
 * @brief broadcasts the information of a single-point nic struct from source to destination, called on the device side
 * 
 * @param[in] nic_src    pointer to the source single-point nic struct
 * @param[out] nic_dst    pointer to the destination single-point nic struct
 */
void _DEVICE_FUNCTION(device_from_file_nic_broadcaster)(
    void* nic_src,
    void* nic_dst
);

/**
 * @brief deallocates a single-point nic struct on device
 * 
 * @param[in] nic           pointer to the single-point nic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_from_file_nic_deallocator)(
    void* nic
);

/**
 * @brief initializes the single-point nic to dynamical_variables according to nic on device
 * 
 * @param[in] nic       pointer to the single-point nic struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_from_file_nic_initializer)(
    void* nic,
    void* dynamical_variables
);

#endif // _HNAF_FROM_FILE_NIC_H_