#ifndef _HOST_MINSTD_RAND0_H
#define _HOST_MINSTD_RAND0_H

/**
 * @file host_minstd_rand0.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief minstd rand0 LCG random number generator on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This header is for a thread-private minstd_rand0 RNG running on host.
 * 
 */

#include "math.h"

#define _HOST_MINSTD_RAND0_A 16807
#define _HOST_MINSTD_RAND0_C 0
#define _HOST_MINSTD_RAND0_M 2147483647

/* state of minstd_rand0 engine */
extern unsigned long _HOST_MINSTD_RAND0_state;
/* The flag of a pre-generated normal random number */
extern int _HOST_MINSTD_RAND0_genrand32_isNormalRNGenerated;
/* The pre-generated normal random number */
extern double _HOST_MINSTD_RAND0_genrand32_preGeneratedRN;

/**
 * @brief set the seed of the thread-private minstd_rand0 engine on host
 * 
 * @param[in] seed seed for RNG
 */
void _HOST_MINSTD_RAND0_genrand32_init(unsigned long seed);

/**
 * @brief generates a random number on [0, 2^32-1]-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random unsigned long
 */
unsigned long _HOST_MINSTD_RAND0_genrand32_int32(void);

/**
 * @brief generates a random number on [0, 2^64-1]-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random unsigned long long
 */
unsigned long long _HOST_MINSTD_RAND0_genrand32_int64(void);

/**
 * @brief generates a random number on [0, 2^63-1]-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random long long
 */
long long _HOST_MINSTD_RAND0_genrand32_int63(void);

/**
 * @brief generates a random double on [0,1]-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random double on [0,1]-interval
 */
double _HOST_MINSTD_RAND0_genrand32_real64_1(void);

/**
 * @brief generates a random double on [0,1)-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random double on [0,1)-interval
 */
double _HOST_MINSTD_RAND0_genrand32_real64_2(void);

/**
 * @brief generates a random double on (0,1)-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random double on (0,1)-interval
 */
double _HOST_MINSTD_RAND0_genrand32_real64_3(void);

/**
 * @brief generates a random long on [0,0x7fffffff]-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random long on [0,0x7fffffff]-interval
 */
long _HOST_MINSTD_RAND0_genrand32_int31(void);

/**
 * @brief generates a random double of 32-bits on [0,1]-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random double of 32-bits on [0,1]-interval
 */
double _HOST_MINSTD_RAND0_genrand32_real1(void);

/**
 * @brief generates a random double of 32-bits on [0,1)-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random double of 32-bits on [0,1)-interval
 */
double _HOST_MINSTD_RAND0_genrand32_real2(void);

/**
 * @brief generates a random double of 32-bits on (0,1)-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random double of 32-bits on (0,1)-interval
 */
double _HOST_MINSTD_RAND0_genrand32_real3(void);

/**
 * @brief generates a random double of 53-bits on [0,1)-interval with the thread-private minstd_rand0 engine on host
 * 
 * @return a uniformly distributed random double of 53-bits on [0,1)-interval
 */
double _HOST_MINSTD_RAND0_genrand32_res53(void);

/**
 * @brief generates a random double of a standard normal distribution with the thread-private minstd_rand0 engine on host
 * 
 * @return a random double of a standard normal distribution with Box-Muller algorithm
 */
double _HOST_MINSTD_RAND0_genrand32_normal(void);

#endif // _HOST_MINSTD_RAND0_H