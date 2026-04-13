#ifndef _HNAF_NUMERICAL_RANDOM_H_
#define _HNAF_NUMERICAL_RANDOM_H_

/**
 * @file numerical_random.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the random libraries dependencies
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This header is for defining the random libraries dependencies and tool macros.
 * One should call the macros when generating random numbers.
 * 
 */

#include "device_minstd_rand0.h"
#include "device_mt19937_32.h"
#include "device_mt19937_64.h"

#include "host_minstd_rand0.h"
#include "host_mt19937_32.h"
#include "host_mt19937_64.h"

/**
 * @brief Random number engines
 * 
 */

// Random number engine generating seeds for each MPE
#define _HOST_GENERAL_RNG _HOST_MINSTD_RAND0_genrand32

// Random number engine on each MPE, which generates seeds for each CPE
#define _HOST_MPE_RNG _HOST_MT19937_RAND0_genrand32

// Random number engine on each CPE
#define _DEVICE_CPE_RNG _DEVICE_MINSTD_RAND0_genrand32

/**
 * @brief Calling random number generators
 * 
 */

/* generates a random number on [0,1]-real-interval - pre-expansion */
#define __HOST_RAND_CLOSED_UNIFORM01(RNG) _TOOL_CONTACT(RNG, _real1)()
/* generates a random number on [0,1]-real-interval */
#define _HOST_RAND_CLOSED_UNIFORM(RNG) __HOST_RAND_CLOSED_UNIFORM01(RNG)

/* generates a random number on (0,1)-real-interval - pre-expansion */
#define __HOST_RAND_OPEN_UNIFORM01(RNG) _TOOL_CONTACT(RNG, _real3)()
/* generates a random number on (0,1)-real-interval */
#define _HOST_RAND_OPEN_UNIFORM(RNG) __HOST_RAND_OPEN_UNIFORM01(RNG)

/* generates a random number on [0,2^32-1]-interval - pre-expansion */
#define __HOST_RAND_INT32(RNG) _TOOL_CONTACT(RNG, _int32)()
/* generates a random number on [0,2^32-1]-interval */
#define _HOST_RAND_INT32(RNG) __HOST_RAND_INT32(RNG)

/* generates a random number from normal distribution - pre-expansion */
#define __HOST_RAND_NORMAL(RNG) _TOOL_CONTACT(RNG, _normal)()
/* generates a random number from normal distribution */
#define _HOST_RAND_NORMAL(RNG) __HOST_RAND_NORMAL(RNG)

/* generates a random number on [0,1]-real-interval - pre-expansion */
#define __DEVICE_RAND_CLOSED_UNIFORM01(RNG) _TOOL_CONTACT(RNG, _real1)()
/* generates a random number on [0,1]-real-interval */
#define _DEVICE_RAND_CLOSED_UNIFORM(RNG) __DEVICE_RAND_CLOSED_UNIFORM01(RNG)

/* generates a random number on (0,1)-real-interval - pre-expansion */
#define __DEVICE_RAND_OPEN_UNIFORM01(RNG) _TOOL_CONTACT(RNG, _real3)()
/* generates a random number on (0,1)-real-interval */
#define _DEVICE_RAND_OPEN_UNIFORM(RNG) __DEVICE_RAND_OPEN_UNIFORM01(RNG)

/* generates a random number on [0,2^32-1]-interval - pre-expansion */
#define __DEVICE_RAND_INT32(RNG) _TOOL_CONTACT(RNG, _int32)()
/* generates a random number on [0,2^32-1]-interval */
#define _DEVICE_RAND_INT32(RNG) __DEVICE_RAND_INT32(RNG)

/* generates a random number from normal distribution - pre-expansion */
#define __DEVICE_RAND_NORMAL(RNG) _TOOL_CONTACT(RNG, _normal)()
/* generates a random number from normal distribution */
#define _DEVICE_RAND_NORMAL(RNG) __DEVICE_RAND_NORMAL(RNG)


#endif // _HNAF_NUMERICAL_RANDOM_H_