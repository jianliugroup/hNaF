#ifndef _HNAF_SPHERICAL_EIC_H_
#define _HNAF_SPHERICAL_EIC_H_

/**
 * @file spherical_eic.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief declares the struct and functions in the spherical electronic initial condition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * The file declares the struct and functions in the spherical electronic initial condition.
 * The spherical initial condition is defined to be that all electronic coordinates share the same norm, resulting in a hyper-spherical distribution. This is the uniform distribution on the constraint momentum-coordinate phase space of electronic DOFs.
 * A legal input should be in the following format:
 *```
RepresentationInitialCondition = <representation>
Gamma = ("H" or "W", with the first as 1/2, and the second as (sqrt(nF+1)-1)/nF)
Density_matrix_mode = <density_matrix_mode>
...
```
 * where `<representation>` can be `diabatic` or `adiabatic`, indicating the representation of the initial condition; `<gamma>` is a double number, indicating the gamma parameter in the spherical initial condition; `<density_matrix_mode>` can be `single_state` or `density_matrix`, indicating whether the initial density matrix is a single state or a general density matrix. If `<density_matrix_mode>` is `single_state`, an additional line should be provided:
 *```
Initial_state = <initial_state>
```
 * where `<initial_state>` is an integer from `0` to `nF-1`, indicating the index of the initial state. If `<density_matrix_mode>` is `density_matrix`, an additional block should be provided:
 *```
Density_matrix
<re_11> <im_11> <re_12> <im_12> ... <re_1nF> <im_1nF>
<re_21> <im_21> <re_22> <im_22> ... <re_2nF> <im_2nF>
...
<re_nF1> <im_nF1> <re_nF2> <im_nF2> ... <re_nFnF> <im_nFnF>
```
 * where `<re_ij>` and `<im_ij>` are double numbers, indicating the real and imaginary parts of the (i,j)-th element of the initial density matrix, respectively.
 * Also note that the initial weight in the TCF of the meyer-miller case is calculated, which is a feature that will be deprecated.
 * The `stiefel_eic` is combined with `meyer_miller_tcf` normally.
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
 * @brief defines the necessary information of a spherical eic
 * 
 */
struct spherical_eic {

    int representation;                 // representation
    int nF;                             // number of electronic states
    dcmplx* initialDensityMatrix;       // nF * nF. initial density matrix
    double gamma;                          // gamma

};

/**
 * @brief allocates memory for a spherical eic on host
 * 
 * @return void*    pointer to the allocated spherical eic struct
 */
void* host_spherical_eic_allocator();

/**
 * @brief parses an eic file and writes the corresponding information to a spherical eic struct
 * 
 * @param[in]  eic_file       path to the eic file
 * @param[in,out]  setup          pointer to the setup struct
 * @param[out]  eic       pointer to the spherical eic struct
 * @param[in]  flag_print     flag for printing the output. 0 for no printing, 1 for printing
 */
void host_spherical_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
);

/**
 * @brief deallocates a spherical eic struct on host
 * 
 * @param[in]  eic            pointer to the spherical eic struct to be deallocated
 */
void host_spherical_eic_deallocator(
    void* eic
);

/**
 * @brief broadcasts the information of a spherical eic struct from source to destination, called on the host side
 * 
 * @param[in]  eic_src  pointer to the source spherical eic struct
 * @param[out]  eic_dst  pointer to the destination spherical eic struct 
 */
void host_spherical_eic_broadcaster(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief allocates memory for a spherical eic on device
 * 
 * @return void*    pointer to the allocated spherical eic struct
 */
void* _DEVICE_FUNCTION(device_spherical_eic_allocator)();

/**
 * @brief broadcasts the information of a spherical eic struct from source to destination, called on the device side
 * 
 * @param[in]  eic_src  pointer to the source spherical eic struct
 * @param[out]  eic_dst  pointer to the destination spherical eic struct 
 */
void _DEVICE_FUNCTION(device_spherical_eic_broadcaster)(
    void* eic_src,
    void* eic_dst
);

/**
 * @brief deallocates a spherical eic struct on device
 * 
 * @param[in]  eic            pointer to the spherical eic struct to be deallocated
 */
void _DEVICE_FUNCTION(device_spherical_eic_deallocator)(
    void* eic
);

/**
 * @brief initializes the spherical eic to dynamical_variables according to eic on device
 * 
 * @param[in]  eic        pointer to the spherical eic struct
 * @param[in]  dynamical_variables    pointer to the dynamical variables struct
 */
void _DEVICE_FUNCTION(device_spherical_eic_initializer)(
    void* eic,
    void* dynamical_variables
);

#endif // _HNAF_SPHERICAL_EIC_H_