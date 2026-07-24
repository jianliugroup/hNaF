#ifndef _HNAF_LAPACKE_HOST_H_
#define _HNAF_LAPACKE_HOST_H_

/**
 * @file lapacke_host.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief contains all the external lapacke headers on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "util/util_simple.h"

#ifndef __CC_HETERO__
#ifndef __LAPACK_INTEL__
#define MKL_Complex16 dcmplx
#include <mkl.h>
#else // __LAPACK_INTEL__
// #include "<your LAPACKE path on host>"
#endif // __LAPACK_INTEL__
#else // __CC_HETERO__
// #include "<your LAPACKE path on host>"
#endif // __CC_HETERO__

#endif // _HNAF_LAPACKE_HOST_H_