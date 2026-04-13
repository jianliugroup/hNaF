#ifndef _HNAF_NUCLEAR_THETA_H_
#define _HNAF_NUCLEAR_THETA_H_

/**
 * @file nuclear_theta_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the time correlation function for nuclear-theta momentums and coordiantes
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the estimator for the heaviside step functions of nuclear momentums and coordinates at time t. The size of the tcf is ntcfs, with ntcfs to be the number of nuclear tcfs.
 * 
 * A legal input is defined to be
 * ```
 * nuclear_theta
 * Number_of_nuclear_theta_TCFs = <int, number of nuclear-theta tcfs>
 * Category_list
 * <+-1/+-2> ... (of length ntcfs. +1 for coordinate pos, -1 for coordinate neg; +2 for momentum pos, -2 for momentum neg)
 * Mode_list
 * <int> ... (of length ntcfs, indicating the mode index starting from 0)
 * Theta_list
 * <double> ... (of length ntcfs, indicating the parameter a in h(x+-a) or h(p+-a))
 * State_list
 * <int> ... (of length ntcfs, indicating the electronic state index starting from 0)
 *  ```
 * 
 * The number of nuclear-theta TCFs indicates the total number of nuclear coordinate and momentum heaviside step functions to be considered in the TCF.
 * 
 * The Category_list indicates heaviside step functions h(x +- a) and h(p +- a) to be estimated. An integer is used for h(x - a) if the input is +1, and h(x + a) for -1, and for h(p - a) if the input is +2, or h(p + a) for -2. The absolute value indicates whether it is coordinate (1) or momentum (2). The sign indicates whether it a trajectory is considered with x (or p) greater (+) or less (-) than the given value. The length of the list should be equal to ntcfs.
 * 
 * The Mode_list indicates which nuclear modes are involved in the nuclear-theta TCFs. The length of the list should be equal to ntcfs. The integer indicates the index of the nuclear mode, starting from 0.
 * 
 * The Theta_list indicates the parameter a in h(x - a) or h(p - a). The length of the list should be equal to ntcfs.
 * 
 * The State_list indicates the electronic state index on which the nuclear-theta TCF is evaluated (i.e., an trajectory is taken into account if it belongs to a specific electronic state, and is weighted by the electronic TCF as well). The length of the list should be equal to ntcfs. The integer indicates the index of the electronic state, starting from 0.
 * 
 * Note that the nuclear_theta_tcf requires a electronic_tcf to be defined at the very first of the TCF section, since some TCFs (e.g., the hill-window TCF and triangle-window TCF) changes the normalization of the electronic states, i.e., changes the expectation of the identity operator in the electronic space. The nuclear_theta_tcf will automatically take into account of such changes.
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
 * @brief defines the necessary information of a nuclear-theta tcf
 * 
 */
struct nuclear_theta_tcf {

    int representationTCF;
    int ntcfs;              // number of tcfs
    int* list_category;     // +1 for coordinate pos, -1 for coordinate neg; +2 for momentum pos, -2 for momentum neg, ntcfs
    int* list_mode;         // mode, ntcfs
    double* list_theta;     // theta, ntcfs
    int* list_state;        // state, ntcfs

};

/**
 * @brief allocates memory for a nuclear-theta tcf on host
 * 
 * @return void*    pointer to the allocated nuclear-theta tcf struct
 */
void* host_nuclear_theta_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to a nuclear-theta tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs
 */
void host_nuclear_theta_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates a nuclear-theta tcf struct on host
 * 
 * @param[in] tcf           pointer to the nuclear-theta tcf struct to be deallocated
 */
void host_nuclear_theta_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of a nuclear-theta tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source nuclear-theta tcf struct
 * @param[out] tcf_dst    pointer to the destination nuclear-theta tcf struct
 */
void host_nuclear_theta_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for a nuclear-theta tcf on device
 * 
 * @return void*    pointer to the allocated nuclear-theta tcf struct
 */
void* _DEVICE_FUNCTION(device_nuclear_theta_tcf_allocator)();

/**
 * @brief broadcasts the information of a nuclear-theta tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source nuclear-theta tcf struct
 * @param[out] tcf_dst    pointer to the destination nuclear-theta tcf struct
 */
void _DEVICE_FUNCTION(device_nuclear_theta_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates a nuclear-theta tcf struct on device
 * 
 * @param[in] tcf           pointer to the nuclear-theta tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_nuclear_theta_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the nuclear-theta tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the nuclear-theta tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (ntcf) entries with nuclear-theta coordinate and momentum (with their powers)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_nuclear_theta_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the nuclear-theta tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the nuclear-theta tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_nuclear_theta_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_NUCLEAR_THETA_H_