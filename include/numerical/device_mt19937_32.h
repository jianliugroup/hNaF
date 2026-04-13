#ifndef _HNAF_DEVICE_MT19937_32_H_
#define _HNAF_DEVICE_MT19937_32_H_

/**
 * @file device_mt19937_32.h
 * @author Takuji Nishimura and Makoto Matsumoto.
 * @brief A C-program for MT19937-32 (2002/1/26 version) on device.
 * @version 1.0
 * 
 * @details
 * This header is for a thread-private mt19937_32 RNG running on device.
 * 
 */

/* 
   A C-program for MT19937, with initialization improved 2002/1/26.
   Coded by Takuji Nishimura and Makoto Matsumoto.

   Before using, initialize the state by using _DEVICE_MT19937_init_genrand32(seed)  
   or _DEVICE_MT19937_init_by_array32(init_key, key_length).

   Copyright (C) 1997 - 2002, Makoto Matsumoto and Takuji Nishimura,
   All rights reserved.                          

   Redistribution and use in source and binary forms, with or without
   modification, are permitted provided that the following conditions
   are met:

     1. Redistributions of source code must retain the above copyright
        notice, this list of conditions and the following disclaimer.

     2. Redistributions in binary form must reproduce the above copyright
        notice, this list of conditions and the following disclaimer in the
        documentation and/or other materials provided with the distribution.

     3. The names of its contributors may not be used to endorse or promote 
        products derived from this software without specific prior written 
        permission.

   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
   A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR
   CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


   Any feedback is very welcome.
   http://www.math.sci.hiroshima-u.ac.jp/~m-mat/MT/emt.html
   email: m-mat @ math.sci.hiroshima-u.ac.jp (remove space)
*/

#include "math.h"

#include "../util/util_simple.h"

/* Period parameters */  
#define _DEVICE_MT19937_32_N 624
#define _DEVICE_MT19937_32_M 397
#define _DEVICE_MT19937_32_MATRIX_A 0x9908b0dfUL   /* constant vector a */
#define _DEVICE_MT19937_32_UPPER_MASK 0x80000000UL /* most significant w-r bits */
#define _DEVICE_MT19937_32_LOWER_MASK 0x7fffffffUL /* least significant r bits */

#ifdef __CC_HETERO__
extern __thread unsigned long _DEVICE_MT19937_32_mt[]; /* the array for the state vector  */
extern __thread int _DEVICE_MT19937_32_mti; /* _DEVICE_MT19937_32_mti==_DEVICE_MT19937_32_N+1 means _DEVICE_MT19937_32_mt[_DEVICE_MT19937_32_N] is not initialized */
/* The flag of a pre-generated normal random number */
extern __thread int _DEVICE_MT19937_genrand32_isNormalRNGenerated;
/* The pre-generated normal random number */
extern __thread double _DEVICE_MT19937_genrand32_preGeneratedRN;
#else // #ifndef __CC_HETERO__
extern unsigned long _DEVICE_MT19937_32_mt[]; /* the array for the state vector  */
extern int _DEVICE_MT19937_32_mti; /* _DEVICE_MT19937_32_mti==_DEVICE_MT19937_32_N+1 means _DEVICE_MT19937_32_mt[_DEVICE_MT19937_32_N] is not initialized */
/* The flag of a pre-generated normal random number */
extern int _DEVICE_MT19937_genrand32_isNormalRNGenerated;
/* The pre-generated normal random number */
extern double _DEVICE_MT19937_genrand32_preGeneratedRN;
#endif // __CC_HETERO__

/**
 * @brief set the seed of the thread-private mt19937_32 engine on device
 * 
 * @param[in] seed seed for RNG
 */
void _DEVICE_MT19937_init_genrand32(unsigned long s);

/**
 * @brief initialize the thread-private mt19937_32 engine on device with an array
 * 
 * @param init_key the array for initializing keys
 * @param key_length the length of the array
 * 
 * @note 
 * initialize by an array with array-length
 * init_key is the array for initializing keys
 * key_length is its length
 * slight change for C++, 2004/2/26
 */
void _DEVICE_MT19937_init_by_array32(unsigned long init_key[], int key_length);

/**
 * @brief generates a random number on [0, 2^32-1]-interval with the thread-private mt19937_32 engine on device
 * 
 * @return a uniformly distributed random unsigned long
 */
unsigned long _DEVICE_MT19937_genrand32_int32(void);

/**
 * @brief generates a random long on [0,0x7fffffff]-interval with the thread-private mt19937_32 engine on device
 * 
 * @return a uniformly distributed random long on [0,0x7fffffff]-interval
 */
long _DEVICE_MT19937_genrand32_int31(void);

/**
 * @brief generates a random double of 32-bits on [0,1]-interval with the thread-private mt19937_32 engine on device
 * 
 * @return a uniformly distributed random double of 32-bits on [0,1]-interval
 */
double _DEVICE_MT19937_genrand32_real1(void);


/**
 * @brief generates a random double of 32-bits on [0,1)-interval with the thread-private mt19937_32 engine on device
 * 
 * @return a uniformly distributed random double of 32-bits on [0,1)-interval
 */
double _DEVICE_MT19937_genrand32_real2(void);

/**
 * @brief generates a random double of 32-bits on (0,1)-interval with the thread-private mt19937_32 engine on device
 * 
 * @return a uniformly distributed random double of 32-bits on (0,1)-interval
 */
double _DEVICE_MT19937_genrand32_real3(void);

/**
 * @brief generates a random double of 53-bits on [0,1)-interval with the thread-private mt19937_32 engine on device
 * 
 * @return a uniformly distributed random double of 53-bits on [0,1)-interval
 */
double _DEVICE_MT19937_genrand32_res53(void) ;

/**
 * @brief generates a random double of a standard normal distribution with the thread-private mt19937_32 engine on device
 * 
 * @return a random double of a standard normal distribution with Box-Muller algorithm
 */
double _DEVICE_MT19937_genrand32_normal(void);

#endif // _HNAF_DEVICE_MT19937_32_H_