#ifndef _HNAF_EQUILIBRIUM_CLASSICAL_NIC_H_
#define _HNAF_EQUILIBRIUM_CLASSICAL_NIC_H_

/**
 * @file equilibrium_classical_nic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the functions in equilibrium classical nuclear initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the data struct and functions for the equilibrium classical nuclear initial condition (nic).
 * The equilibrium classical nic samples the initial positions and momenta of the nuclear degrees of freedom from the classical Boltzmann distribution of a harmonic oscillator.
 * A legal input nic file should contain the following information:
 *```
Betatype = <diy/system>
...(if diy, then provide Betalist)
Freqtype = <diy/system>
...(if diy, then provide Freqlist)
Masstype = <diy/system>
...(if diy, then provide Masslist)
Coordinate_type = <diy/system>
...(if diy, then provide Coordinate)
Momentum_type = <diy/system>
...(if diy, then provide Momentum)
```
 * diy: Input the Betalist/Freqlist/Masslist/Coordinate/Momentum directly in the following format:
 *```
<name of the list>
v1 v2 v3 ... vn
```
 * system: Use the Betalist/Freqlist/Masslist defined in the system struct.
 * Beta is the inverse temperature 1/kT. Freq is the frequency of harmonic oscillator of each mode, and Mass is the mass of each mode. Coordinate is the coordinate center of each mode. Momentum is the momentum center of each mode. All units are in atomic units.
 * The number of modes n should be consistent with the one defined in the system struct.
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
 * @brief defines the necessary information of an equilibrium classical nic
 * 
 */
struct equilibrium_classical_nic {
    
    // X = GRN / sqrtAlpha / sqrtQcf + x0
    // P = GRN * sqrtAlpha / sqrtQcf + p0

    int nN;                                     // number of modes
    double* sqrtAlphaList;                      // nN. sqrt(alpha) = sqrt(m w / hb)
    double* sqrtQcfList;                        // nN. sqrt(qcf) = sqrt(2 tanh (b w hb / 2))
    double* positionList;                       // position list, nN
    double* momentumList;                       // momentum list, nN

};

/**
 * @brief allocates memory for an equilibrium classical nic on host
 * 
 * @return void*    pointer to the allocated equilibrium classical nic struct
 */
void* host_equilibrium_classical_nic_allocator();

/**
 * @brief parses a nic file and writes the corresponding information to an equilibrium classical nic struct
 * 
 * @param[in] nic_file      path to the nic file
 * @param[in] setup         pointer to the setup struct
 * @param[in] system        pointer to the system struct, where mass and frequency of all modes need to be defined
 * @param[out] nic           pointer to the nic struct
 * @param[in] flag_print     flag for printing outputs. 0 for no printing, 1 for printing.
 */
void host_equilibrium_classical_nic_parser(
    char* nic_file,
    void* setup,
    void* system,
    void* nic,
    int flag_print
);

/**
 * @brief deallocates an equilibrium classical nic struct on host
 * 
 * @param[in] nic           pointer to the equilibrium classical nic struct to be deallocated
 */
void host_equilibrium_classical_nic_deallocator(
    void* nic
);

/**
 * @brief broadcasts the information of an equilibrium classical nic struct from source to destination, called on the host side
 * 
 * @param[in] nic_src    pointer to the source equilibrium classical nic struct
 * @param[out] nic_dst    pointer to the destination equilibrium classical nic struct
 */
void host_equilibrium_classical_nic_broadcaster(
    void* nic_src,
    void* nic_dst
);

/**
 * @brief allocates memory for an equilibrium classical nic on device
 * 
 * @return void*    pointer to the allocated equilibrium classical nic struct
 */
void* _DEVICE_FUNCTION(device_equilibrium_classical_nic_allocator)();

/**
 * @brief broadcasts the information of an equilibrium classical nic struct from source to destination, called on the device side
 * 
 * @param[in] nic_src    pointer to the source equilibrium classical nic struct
 * @param[out] nic_dst    pointer to the destination equilibrium classical nic struct
 */
void _DEVICE_FUNCTION(device_equilibrium_classical_nic_broadcaster)(
    void* nic_src,
    void* nic_dst
);

/**
 * @brief deallocates an equilibrium classical nic struct on device
 * 
 * @param[in] nic           pointer to the equilibrium classical nic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_equilibrium_classical_nic_deallocator)(
    void* nic
);

/**
 * @brief initializes the equilibrium classical nic to dynamical_variables according to nic on device
 * 
 * @param[in] nic       pointer to the equilibrium classical nic struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_equilibrium_classical_nic_initializer)(
    void* nic,
    void* dynamical_variables
);

#endif // _HNAF_EQUILIBRIUM_CLASSICAL_NIC_H_