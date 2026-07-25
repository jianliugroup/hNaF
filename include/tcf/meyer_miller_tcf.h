#ifndef _HNAF_MEYER_MILLER_H_
#define _HNAF_MEYER_MILLER_H_

/**
 * @file meyer_miller_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the meyer-miller time correlation function for electronic population and coherence
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the meyer-miller time correlation function (tcf) for electronic population and coherence. The size of the tcf is F*F*2, with F to be the number of electronic states.
 * 
 * The meyer-miller tcfs for electronic population and coherence.
 * See H.-D. Meyer and W. H. Miller J. Chem. Phys. 70, 7, 3214-3223 (1979).
 * 
 * A legal input is defined to be
 * ```
 * meyer_miller
 * RepresentationCorrelationFunction = <adiabatic/diabatic>
 * Gamma = (Z = 0, H = 0.5, W = gamma_W, T = 1/3)
 * ```
 * 
 * The representation of the correlation function can be either adiabatic or diabatic.
 * The Gamma factor is the so-called ZPE parameter, and is related to the radius of the constraint coordinate-momentum phase space. The value of Gamma should be no less thant -1/F, with F to be the number of electronic states.
 * 
 * The meyer-miller tcf is used with spherical or stiefel initial condition for electronic coordinates, parametrized with the same Gamma. Also the corresponding dynamics is of the same Gamma.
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
 * @brief defines the necessary information of a meyer-miller tcf
 * 
 */
struct meyer_miller_tcf {

    int representation;
    int nF;
    double gamma;

};

/**
 * @brief allocates memory for a meyer-miller tcf on host
 * 
 * @return void*    pointer to the allocated meyer-miller tcf struct
 */
void* host_meyer_miller_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to a meyer-miller tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs
 */
void host_meyer_miller_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates a meyer-miller tcf struct on host
 * 
 * @param[in] tcf           pointer to the meyer-miller tcf struct to be deallocated
 */
void host_meyer_miller_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of a meyer-miller tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source meyer-miller tcf struct
 * @param[out] tcf_dst    pointer to the destination meyer-miller tcf struct
 */
void host_meyer_miller_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for a meyer-miller tcf on device
 * 
 * @return void*    pointer to the allocated meyer-miller tcf struct
 */
void* _DEVICE_FUNCTION(device_meyer_miller_tcf_allocator)();

/**
 * @brief broadcasts the information of a meyer-miller tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source meyer-miller tcf struct
 * @param[out] tcf_dst    pointer to the destination meyer-miller tcf struct
 */
void _DEVICE_FUNCTION(device_meyer_miller_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates a meyer-miller tcf struct on device
 * 
 * @param[in] tcf           pointer to the meyer-miller tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_meyer_miller_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the meyer-miller tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the meyer-miller tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (F*F*2) entries with density matrix elements (real and imaginary)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_meyer_miller_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the meyer-miller tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the meyer-miller tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_meyer_miller_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_MEYER_MILLER_H_