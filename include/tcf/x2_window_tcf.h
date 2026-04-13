#ifndef _HNAF_X2_WINDOW_H_
#define _HNAF_X2_WINDOW_H_

/**
 * @file x2_window_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the x2 time correlation function for electronic population and coherence
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the x2 time correlation function (tcf) for electronic population and coherence.The size of the tcf is (F*F*2+1), with F to be the number of electronic states. The last 1 is used to store an overall normalization factor, and all diagonals **SHOULD** be normalized by this factor in the **POST-PROCESSING** to maintain normalization. The normalization factor is left to show the percentage of available trajectories at each snapshot.
 * 
 * See the following references for details.
 * Y. Shang, X. Cheng and J. Liu Fundam. Res. (arXiv.2503.16062v1)
 * B. Wu, B. Li, X. He, X. Cheng, J. Ren and J. Liu J. Chem. Theory Comput. 21, 8, 3775-3813 (2025)
 * 
 * A legal input is defined to be
 * ```
 * x2_window
 * RepresentationCorrelationFunction = <diabatic / adiabatic>
 * Gamma = <value>
 * ```
 * where the RepresentationCorrelationFunction defines the representation of the correlation function, which can be either diabatic or adiabatic, and Gamma is the rescaling parameter in the x2 method, required to be 
 * \f[\gamma_W = \frac{\sqrt{F+1}-1}{F}\f]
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
 * @brief defines the necessary information of the x2 tcf
 * 
 */
struct x2_window_tcf {

    int representation;
    int nF;
    double gamma;

};

/**
 * @brief allocates memory for the x2 tcf on host
 * 
 * @return void*    pointer to the allocated x2 tcf struct
 */
void* host_x2_window_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to the x2 tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs
 */
void host_x2_window_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates the x2 tcf struct on host
 * 
 * @param[in] tcf           pointer to the x2 tcf struct to be deallocated
 */
void host_x2_window_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of the x2 tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source x2 tcf struct
 * @param[out] tcf_dst    pointer to the destination x2 tcf struct
 */
void host_x2_window_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for the x2 tcf on device
 * 
 * @return void*    pointer to the allocated x2 tcf struct
 */
void* _DEVICE_FUNCTION(device_x2_window_tcf_allocator)();

/**
 * @brief broadcasts the information of the x2 tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source x2 tcf struct
 * @param[out] tcf_dst    pointer to the destination x2 tcf struct
 */
void _DEVICE_FUNCTION(device_x2_window_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates the x2 tcf struct on device
 * 
 * @param[in] tcf           pointer to the x2 tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_x2_window_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the x2 tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the x2 tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (F*F*2+1) entries with density matrix elements (real and imaginary, and an overall normalization factor)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_x2_window_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the x2 tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the x2 tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_x2_window_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_X2_WINDOW_H_