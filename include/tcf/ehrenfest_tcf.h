#ifndef _HNAF_EHRENFEST_H_
#define _HNAF_EHRENFEST_H_

/**
 * @file ehrenfest_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the ehrenfest time correlation function for electronic population and coherence
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the ehrenfest time correlation function (tcf) for electronic population and coherence by \f(\rho_{ij} = c_i c^*_j\f).The size of the tcf is (F*F*2), with F to be the number of electronic states.
 * A legal input is defined to be
 *```
ehrenfest
RepresentationCorrelationFunction = <diabatic / adiabatic>
```
 * The corresponding dynamics is mean-field dynamics (with gamma=0) and single-point initial condition.
 *
 * The electronic initial condition corresponding to the TCF is the single-point initial condition.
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
 * @brief defines the necessary information of an ehrenfest tcf
 * 
 */
struct ehrenfest_tcf {

    int representation;
    int nF;

};

/**
 * @brief allocates memory for an ehrenfest tcf on host
 * 
 * @return void*    pointer to the allocated ehrenfest tcf struct
 */
void* host_ehrenfest_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to an ehrenfest tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs. 0 for no printing, 1 for printing.
 */
void host_ehrenfest_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates an ehrenfest tcf struct on host
 * 
 * @param[in] tcf           pointer to the ehrenfest tcf struct to be deallocated
 */
void host_ehrenfest_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of an ehrenfest tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source ehrenfest tcf struct
 * @param[out] tcf_dst    pointer to the destination ehrenfest tcf struct
 */
void host_ehrenfest_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for an ehrenfest tcf on device
 * 
 * @return void*    pointer to the allocated ehrenfest tcf struct
 */
void* _DEVICE_FUNCTION(device_ehrenfest_tcf_allocator)();

/**
 * @brief broadcasts the information of an ehrenfest tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source ehrenfest tcf struct
 * @param[out] tcf_dst    pointer to the destination ehrenfest tcf struct
 */
void _DEVICE_FUNCTION(device_ehrenfest_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates an ehrenfest tcf struct on device
 * 
 * @param[in] tcf           pointer to the ehrenfest tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_ehrenfest_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the ehrenfest tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the ehrenfest tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (F*F*2) entries with density matrix elements (real and imaginary)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_ehrenfest_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the ehrenfest tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the ehrenfest tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_ehrenfest_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_EHRENFEST_H_