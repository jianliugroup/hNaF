#ifndef _HNAF_NUCLEAR_H_
#define _HNAF_NUCLEAR_H_

/**
 * @file nuclear_tcf.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the time correlation function for nuclear momentums and coordiantes
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the estimator for powers of nuclear momentums and coordinates at time t. The size of the tcf is ntcfs, with ntcfs to be the number of nuclear tcfs.
 * 
 * A legal input is defined to be
 * ```
 * nuclear
 * Number_of_nuclear_TCFs = <int, number of nuclear tcfs>
 * Type_category = <same/diy>
 * ...
 * Type_mode = <all/diy>
 * ...
 * ```
 * 
 * The number of nuclear TCFs indicates the total number of nuclear coordinate and momentum powers to be considered in the TCF.
 * 
 * The type_category indicates powers x^n and p^m to be estimated. An integer is used for x^n if the input n is positive, and for p^m if the input -m is negative. The absolute value indicates the power. The type can be either "same" or "diy". If it is "same", then all the nuclear TCFs have the same category, which is specified in the next line as "Category = <int>". If it is "diy", then the categories of different nuclear TCFs are specified in the next line as "Category_list", followed by a list of integers of length ntcfs.
 * 
 * The type_mode indicates which nuclear modes are involved in the nuclear TCFs. The type can be either "all" or "diy". If it is "all", then all the nuclear modes participate in the TCF, and the number of nuclear TCFs should be equal to the number of nuclear modes. If it is "diy", then the modes of different nuclear TCFs are specified in the next line as "Mode_list", followed by a list of integers of length ntcfs. The integer indicates the index of the nuclear mode, starting from 0.
 * 
 * Note that the nuclear_tcf requires a electronic_tcf to be defined at the very first of the TCF section, since some TCFs (e.g., the hill-window TCF and triangle-window TCF) changes the normalization of the electronic states, i.e., changes the expectation of the identity operator in the electronic space. The nuclear_tcf will automatically take into account of such changes.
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
 * @brief defines the necessary information of a nuclear tcf
 * 
 */
struct nuclear_tcf {

    int ntcfs;          // number of tcfs
    int* list_category; // positive for coordinate and negative for momentum
    int* list_mode;     // mode

};

/**
 * @brief allocates memory for a nuclear tcf on host
 * 
 * @return void*    pointer to the allocated nuclear tcf struct
 */
void* host_nuclear_tcf_allocator();

/**
 * @brief parses a tcf file and writes the corresponding information to a nuclear tcf struct
 * 
 * @param[in] tcf_file      path to the tcf file
 * @param[in] setup         pointer to the setup struct
 * @param[out] tcf           pointer to the tcf struct
 * @param[in] iTCF          index of tcf
 * @param[in] flag_print     flag for printing outputs
 */
void host_nuclear_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
);

/**
 * @brief deallocates a nuclear tcf struct on host
 * 
 * @param[in] tcf           pointer to the nuclear tcf struct to be deallocated
 */
void host_nuclear_tcf_deallocator(
    void* tcf
);

/**
 * @brief broadcasts the information of a nuclear tcf struct from source to destination, called on the host side
 * 
 * @param[in] tcf_src    pointer to the source nuclear tcf struct
 * @param[out] tcf_dst    pointer to the destination nuclear tcf struct
 */
void host_nuclear_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief allocates memory for a nuclear tcf on device
 * 
 * @return void*    pointer to the allocated nuclear tcf struct
 */
void* _DEVICE_FUNCTION(device_nuclear_tcf_allocator)();

/**
 * @brief broadcasts the information of a nuclear tcf struct from source to destination, called on the device side
 * 
 * @param[in] tcf_src    pointer to the source nuclear tcf struct
 * @param[out] tcf_dst    pointer to the destination nuclear tcf struct
 */
void _DEVICE_FUNCTION(device_nuclear_tcf_broadcaster)(
    void* tcf_src,
    void* tcf_dst
);

/**
 * @brief deallocates a nuclear tcf struct on device
 * 
 * @param[in] tcf           pointer to the nuclear tcf struct to be deallocated
 */
void _DEVICE_FUNCTION(device_nuclear_tcf_deallocator)(
    void* tcf
);

/**
 * @brief calculate the nuclear tcf w.r.t. dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the nuclear tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 * @param[out] tcf_result   pointer to the tcf result, of (ntcf) entries with nuclear coordinate and momentum (with their powers)
 * @param[in] electronic_tcf pointer to the referred electronic tcf, here of (NULL)
 */
void _DEVICE_FUNCTION(device_nuclear_tcf_tcf)(
    void* tcf,
    void* dynamical_variables,
    double* tcf_result,
    void* electronic_tcf
);

/**
 * @brief initializes the nuclear tcf to dynamical_variables according to tcf on device
 * 
 * @param[in] tcf       pointer to the nuclear tcf struct
 * @param[in] dynamical_variables   pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_nuclear_tcf_initializer)(
    void* tcf,
    void* dynamical_variables
);

#endif // _HNAF_NUCLEAR_H_