#ifndef _HNAF_LAPACKE_DEVICE_H_
#define _HNAF_LAPACKE_DEVICE_H_

/**
 * @file lapacke_device.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief contains external includes of LAPACKE on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "util/util_simple.h"

#ifndef __CC_HETERO__
#ifndef __LAPACK_INTEL__
#define MKL_Complex16 dcmplx
#include <mkl.h>
#else // __LAPACK_INTEL__
// #include "<your LAPACKE path on device>"
#endif // __LAPACK_INTEL__
#else // __CC_HETERO__
#include <athread.h>
#include <slave.h>
// #include "<your LAPACKE path on device>"
#endif // __CC_HETERO__

#endif // _HNAF_LAPACKE_DEVICE_H_