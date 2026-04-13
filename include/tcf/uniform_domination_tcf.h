#ifndef _HNAF_UNIFORM_DOMINATION_H_
#define _HNAF_UNIFORM_DOMINATION_H_

/**
 * @file uniform_domination_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the uniform-domination time correlation function for electronic population and coherence
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the uniform-domination time correlation function (tcf) for electronic population and coherence. The size of the tcf is F*F*2, with F to be the number of electronic states.
 * 
 * See the following references for details:
 * Y. Shang, X. Cheng and J. Liu Fundam. Res. (arXiv.2503.16062v1)
 * B. Wu, B. Li, X. He, X. Cheng, J. Ren and J. Liu J. Chem. Theory Comput. 21, 8, 3775-3813 (2025)
 * 
 * A legal input is defined to be
 * ```
 * uniform_domination
 * RepresentationCorrelationFunction = <adiabatic>
 * ```
 * where the keyword "uniform_domination" indicates the use of the uniform-domination tcf, and "RepresentationCorrelationFunction" indicates the representation of the correlation function, which can be either "diabatic" or "adiabatic".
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
 * @brief defines the necessary information of the uniform-domination tcf
 * 
 */
struct uniform_domination_tcf {

    int representation;
    int nF;

    double alpha;
    double beta;
    double gamma;
    
};

/**
 * @brief allocates memory for the uniform-domination tcf on host
 * 
 * @return void*    pointer to the allocated uniform-domination tcf struct
 */
void* host_uniform_domination_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to the uniform-domination tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs
 */
void host_uniform_domination_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates the uniform-domination tcf struct on host
 * 
 * @param[in] tcf           pointer to the uniform-domination tcf struct to be deallocated
 */
void host_uniform_domination_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of the uniform-domination tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source uniform-domination tcf struct
 * @param[out] tcf_dst    pointer to the destination uniform-domination tcf struct
 */
void host_uniform_domination_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for the uniform-domination tcf on device
 * 
 * @return void*    pointer to the allocated uniform-domination tcf struct
 */
void* _DEVICE_FUNCTION(device_uniform_domination_tcf_allocator)();

/**
 * @brief broadcasts the information of the uniform-domination tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source uniform-domination tcf struct
 * @param[out] tcf_dst    pointer to the destination uniform-domination tcf struct
 */
void _DEVICE_FUNCTION(device_uniform_domination_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates the uniform-domination tcf struct on device
 * 
 * @param[in] tcf           pointer to the uniform-domination tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_uniform_domination_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the uniform-domination tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the uniform-domination tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (F*F*2) entries with density matrix elements (real and imaginary)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_uniform_domination_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the uniform-domination tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the uniform-domination tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_uniform_domination_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_UNIFORM_DOMINATION_H_