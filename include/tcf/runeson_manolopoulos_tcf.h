#ifndef _HNAF_RUNESON_MANOLOPOULOS_H_
#define _HNAF_RUNESON_MANOLOPOULOS_H_

/**
 * @file runeson_manolopoulos_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the runeson-manolopoulos time correlation function for electronic population and coherence under diabatic representation.
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the runeson-manolopoulos time correlation function (tcf) for electronic population and coherence under diabatic representation. The size of the tcf is (F*F*2), with F to be the number of electronic states.
 *
 * See the following references for details of the TCF formalism.
 * See J. E. Runeson and D. E. Manolopoulos J. Chem. Phys. 159, 094115 (2023).
 * 
 * Note that this module only defines the TCF for (population-population) and (population-coherence) terms, i.e., the initial density matrix cannot be a general density matrix with non-zero off-diagonal terms. Instead, it should be a diagonal pure state with only one diagonal term being 1 at the very beginning.
 * 
 * A legal input is defined to be
 * ```
 * runeson_manolopoulos
 * RepresentationCorrelationFunction = <diabatic / adiabatic>
 * ```
 * where the RepresentationCorrelationFunction defines the representation of the correlation function, which can be either diabatic or adiabatic. The corresponding dynamics is msmash and the corresponding electronic initial condition is the `uniform_domination_eic` initial condition.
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
 * @brief defines the necessary information of the runeson-manolopoulos tcf
 * 
 */
struct runeson_manolopoulos_tcf {

    int representation;
    int nF;

    double alpha;
    double beta;
    double gamma;
    
};

/**
 * @brief allocates memory for the runeson-manolopoulos tcf on host
 * 
 * @return void*    pointer to the allocated runeson-manolopoulos tcf struct
 */
void* host_runeson_manolopoulos_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to the runeson-manolopoulos tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs
 */
void host_runeson_manolopoulos_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates the runeson-manolopoulos tcf struct on host
 * 
 * @param[in] tcf           pointer to the runeson-manolopoulos tcf struct to be deallocated
 */
void host_runeson_manolopoulos_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of the runeson-manolopoulos tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source runeson-manolopoulos tcf struct
 * @param[out] tcf_dst    pointer to the destination runeson-manolopoulos tcf struct
 */
void host_runeson_manolopoulos_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for the runeson-manolopoulos tcf on device
 * 
 * @return void*    pointer to the allocated runeson-manolopoulos tcf struct
 */
void* _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_allocator)();

/**
 * @brief broadcasts the information of the runeson-manolopoulos tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source runeson-manolopoulos tcf struct
 * @param[out] tcf_dst    pointer to the destination runeson-manolopoulos tcf struct
 */
void _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates the runeson-manolopoulos tcf struct on device
 * 
 * @param[in] tcf           pointer to the runeson-manolopoulos tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the runeson-manolopoulos tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the runeson-manolopoulos tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (F*F*2) entries with density matrix elements (real and imaginary)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the runeson-manolopoulos tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the runeson-manolopoulos tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_RUNESON_MANOLOPOULOS_H_