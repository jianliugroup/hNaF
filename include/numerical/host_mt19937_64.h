#ifndef _HNAF_HOST_MT19937_64_H_
#define _HNAF_HOST_MT19937_64_H_

/**
 * @file host_mt19937_64.h
 * @author Takuji Nishimura and Makoto Matsumoto.
 * @brief A C-program for MT19937-64 (2004/9/29 version) on host.
 * @version 1.0
 * 
 * @details
 * This header is for a thread-private mt19937_64 RNG running on host.
 * 
 */

/* 
   A C-program for MT19937-64 (2004/9/29 version).
   Coded by Takuji Nishimura and Makoto Matsumoto.

   This is a 64-bit version of Mersenne Twister pseudorandom number
   generator.

   Before using, initialize the state by using _HOST_MT19937_init_genrand64(seed)  
   or _HOST_MT19937_init_by_array64(init_key, key_length).

   Copyright (C) 2004, Makoto Matsumoto and Takuji Nishimura,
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

   References:
   T. Nishimura, ``Tables of 64-bit Mersenne Twisters''
     ACM Transactions on Modeling and 
     Computer Simulation 10. (2000) 348--357.
   M. Matsumoto and T. Nishimura,
     ``Mersenne Twister: a 623-dimensionally equidistributed
       uniform pseudorandom number generator''
     ACM Transactions on Modeling and 
     Computer Simulation 8. (Jan. 1998) 3--30.

   Any feedback is very welcome.
   http://www.math.hiroshima-u.ac.jp/~m-mat/MT/emt.html
   email: m-mat @ math.sci.hiroshima-u.ac.jp (remove spaces)
*/

#include "math.h"

#define _HOST_MT19937_GENRAND64_NN 312
#define _HOST_MT19937_GENRAND64_MM 156
#define _HOST_MT19937_GENRAND64_MATRIX_A 0xB5026F5AA96619E9ULL
#define _HOST_MT19937_GENRAND64_UM 0xFFFFFFFF80000000ULL /* Most significant 33 bits */
#define _HOST_MT19937_GENRAND64_LM 0x7FFFFFFFULL /* Least significant 31 bits */

/* The array for the state vector */
extern unsigned long long _HOST_MT19937_genrand64_mt[]; 
/* _HOST_MT19937_genrand64_mti==_HOST_MT19937_GENRAND64_NN+1 means _HOST_MT19937_genrand64_mt[_HOST_MT19937_GENRAND64_NN] is not initialized */
extern int _HOST_MT19937_genrand64_mti; 
/* The flag of a pre-generated normal random number */
extern int _HOST_MT19937_genrand64_isNormalRNGenerated;
/* The pre-generated normal random number */
extern double _HOST_MT19937_genrand64_preGeneratedRN;

/**
 * @brief set the seed of the thread-private mt19937_64 engine on host
 * 
 * @param[in] seed seed for RNG
 */
void _HOST_MT19937_init_genrand64(unsigned long long seed);

/**
 * @brief initialize the thread-private mt19937_64 engine on host with an array
 * 
 * @param init_key the array for initializing keys
 * @param key_length the length of the array
 * 
 * @note 
 * initialize by an array with array-length
 * init_key is the array for initializing keys
 * key_length is its length
 */
void _HOST_MT19937_init_by_array64(unsigned long long init_key[],
		     unsigned long long key_length);

/**
 * @brief generates a random number on [0, 2^64-1]-interval with the thread-private mt19937_64 engine on host
 * 
 * @return a uniformly distributed random unsigned long
 */
unsigned long long _HOST_MT19937_genrand64_int64(void);

/**
 * @brief generates a random long on [0,2^63-1]-interval with the thread-private mt19937_64 engine on host
 * 
 * @return a uniformly distributed random long on [0,2^63-1]-interval
 */
long long _HOST_MT19937_genrand64_int63(void);

/**
 * @brief generates a random double of 64-bits on [0,1]-interval with the thread-private mt19937_64 engine on host
 * 
 * @return a uniformly distributed random double on [0,1]-interval
 */
double _HOST_MT19937_genrand64_real1(void);

/**
 * @brief generates a random double of 64-bits on [0,1)-interval with the thread-private mt19937_64 engine on host
 * 
 * @return a uniformly distributed random double on [0,1)-interval
 */
double _HOST_MT19937_genrand64_real2(void);

/**
 * @brief generates a random double of 64-bits on (0,1)-interval with the thread-private mt19937_64 engine on host
 * 
 * @return a uniformly distributed random double on (0,1)-interval
 */
double _HOST_MT19937_genrand64_real3(void);

/**
 * @brief generates a random double of a standard normal distribution with the thread-private mt19937_64 engine on host
 * 
 * @return a random double of a standard normal distribution with Box-Muller algorithm
 */
double _HOST_MT19937_genrand64_normal(void);

#endif // _HNAF_HOST_MT19937_64_H_