#ifndef _HNAF_MANNOUCH_RICHARDSON_DIABATIC_H_
#define _HNAF_MANNOUCH_RICHARDSON_DIABATIC_H_

/**
 * @file mannouch_richardson_diabatic_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the mannouch-richardson time correlation function for electronic population and coherence under diabatic representation.
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the mannouch-richardson time correlation function (tcf) for electronic population and coherence, transformed under diabatic representation. The size of the tcf is F*F*2, with F to be the number of electronic states.
 * 
 * The mannouch-richardson tcfs for electronic population and coherence, diabatic.
 * See  J. R. Mannouch and J. O. Richardson J. Chem. Phys. 158, 104111 (2023).
 * Note that this tcf only stands for F = 2.
 * 
 * A legal input is defined to be
 * ```
 * mannouch_richardson_diabatic
 * RepresentationCorrelationFunction = <diabatic>
 * Density_matrix_mode = <single_state/density_matrix>
 * ...
 * ```
 * 
 * The representation of the correlation function should be diabatic only.
 * 
 * The "..." depends on the choice of Density_matrix_mode.
 * 
 * If Density_matrix_mode = single_state, then
 * ```
 * Initial_state = <int>
 * ```
 * where Initial_state is the index of the initial diabatic state, starting from 0.
 * 
 * If Density_matrix_mode = density_matrix, then
 * ```
 * Density_matrix
 * <ReP11> <ImP11> <ReP12> <ImP12>
 * <ReP21> <ImP21> <ReP22> <ImP22>
 * ```
 * where Pij is the (i,j)-th entry of the initial density matrix under diabatic representation.
 * 
 * The related dynamics is the MASH dynamics, and the corresponding initial condition of electronic DOFs should be sampled on a sphere with \f(\gamma=0\f).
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
 * @brief defines the necessary information of the mannouch_richardson tcf
 * 
 */
struct mannouch_richardson_diabatic_tcf {

    int representation;
    int nF;
    dcmplx* initialDensityMatrix;

};

/**
 * @brief allocates memory for the mannouch_richardson tcf on host
 * 
 * @return void*    pointer to the allocated mannouch_richardson tcf struct
 */
void* host_mannouch_richardson_diabatic_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to the mannouch_richardson tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs
 */
void host_mannouch_richardson_diabatic_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates the mannouch_richardson tcf struct on host
 * 
 * @param[in] tcf           pointer to the mannouch_richardson tcf struct to be deallocated
 */
void host_mannouch_richardson_diabatic_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of the mannouch_richardson tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source mannouch_richardson tcf struct
 * @param[out] tcf_dst    pointer to the destination mannouch_richardson tcf struct
 */
void host_mannouch_richardson_diabatic_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for the mannouch_richardson tcf on device
 * 
 * @return void*    pointer to the allocated mannouch_richardson tcf struct
 */
void* _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_allocator)();

/**
 * @brief broadcasts the information of the mannouch_richardson tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source mannouch_richardson tcf struct
 * @param[out] tcf_dst    pointer to the destination mannouch_richardson tcf struct
 */
void _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates the mannouch_richardson tcf struct on device
 * 
 * @param[in] tcf           pointer to the mannouch_richardson tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the mannouch_richardson tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the mannouch_richardson tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (F*F*2+1) entries with density matrix elements (real and imaginary, and an overall normalization factor)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the mannouch_richardson tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the mannouch_richardson tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_MANNOUCH_RICHARDSON_DIABATIC_H_