/**
 * @file host_mt19937_32.c
 * @author Takuji Nishimura and Makoto Matsumoto. Modified by Bingqi Li (bqli@pku.edu.cn).
 * @brief A C-program for MT19937-32 (2002/1/26 version) on host.
 * @version  0.0.0.A
 * 
 * @copyright This is a program coded by Takuji Nishimura and Makoto Matsumoto senseitachi. Variables are renamed to fit heterogeneous platforms.
 */


/* 
   A C-program for MT19937, with initialization improved 2002/1/26.
   Coded by Takuji Nishimura and Makoto Matsumoto.

   Before using, initialize the state by using _HOST_MT19937_init_genrand32(seed)  
   or _HOST_MT19937_init_by_array32(init_key, key_length).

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

#include "../../../include/numerical/host_mt19937_32.h"

unsigned long _HOST_MT19937_32_mt[_HOST_MT19937_32_N]; /* the array for the state vector  */
int _HOST_MT19937_32_mti=_HOST_MT19937_32_N+1; /* _HOST_MT19937_32_mti==_HOST_MT19937_32_N+1 means _HOST_MT19937_32_mt[_HOST_MT19937_32_N] is not initialized */
/* The flag of a pre-generated normal random number */
int _HOST_MT19937_genrand32_isNormalRNGenerated;
/* The pre-generated normal random number */
double _HOST_MT19937_genrand32_preGeneratedRN;

/* initializes _HOST_MT19937_32_mt[_HOST_MT19937_32_N] with a seed */
void _HOST_MT19937_init_genrand32(unsigned long s)
{
    _HOST_MT19937_32_mt[0]= s & 0xffffffffUL;
    for (_HOST_MT19937_32_mti=1; _HOST_MT19937_32_mti<_HOST_MT19937_32_N; _HOST_MT19937_32_mti++) {
        _HOST_MT19937_32_mt[_HOST_MT19937_32_mti] = 
	    (1812433253UL * (_HOST_MT19937_32_mt[_HOST_MT19937_32_mti-1] ^ (_HOST_MT19937_32_mt[_HOST_MT19937_32_mti-1] >> 30)) + _HOST_MT19937_32_mti); 
        /* See Knuth TAOCP Vol2. 3rd Ed. P.106 for multiplier. */
        /* In the previous versions, MSBs of the seed affect   */
        /* only MSBs of the array _HOST_MT19937_32_mt[].                        */
        /* 2002/01/09 modified by Makoto Matsumoto             */
        _HOST_MT19937_32_mt[_HOST_MT19937_32_mti] &= 0xffffffffUL;
        /* for >32 bit machines */
    }
}

/* initialize by an array with array-length */
/* init_key is the array for initializing keys */
/* key_length is its length */
/* slight change for C++, 2004/2/26 */
void _HOST_MT19937_init_by_array32(unsigned long init_key[], int key_length)
{
    int i, j, k;
    _HOST_MT19937_init_genrand32(19650218UL);
    i=1; j=0;
    k = (_HOST_MT19937_32_N>key_length ? _HOST_MT19937_32_N : key_length);
    for (; k; k--) {
        _HOST_MT19937_32_mt[i] = (_HOST_MT19937_32_mt[i] ^ ((_HOST_MT19937_32_mt[i-1] ^ (_HOST_MT19937_32_mt[i-1] >> 30)) * 1664525UL))
          + init_key[j] + j; /* non linear */
        _HOST_MT19937_32_mt[i] &= 0xffffffffUL; /* for WORDSIZE > 32 machines */
        i++; j++;
        if (i>=_HOST_MT19937_32_N) { _HOST_MT19937_32_mt[0] = _HOST_MT19937_32_mt[_HOST_MT19937_32_N-1]; i=1; }
        if (j>=key_length) j=0;
    }
    for (k=_HOST_MT19937_32_N-1; k; k--) {
        _HOST_MT19937_32_mt[i] = (_HOST_MT19937_32_mt[i] ^ ((_HOST_MT19937_32_mt[i-1] ^ (_HOST_MT19937_32_mt[i-1] >> 30)) * 1566083941UL))
          - i; /* non linear */
        _HOST_MT19937_32_mt[i] &= 0xffffffffUL; /* for WORDSIZE > 32 machines */
        i++;
        if (i>=_HOST_MT19937_32_N) { _HOST_MT19937_32_mt[0] = _HOST_MT19937_32_mt[_HOST_MT19937_32_N-1]; i=1; }
    }

    _HOST_MT19937_32_mt[0] = 0x80000000UL; /* MSB is 1; assuring non-zero initial array */ 
}

/* generates a random number on [0,0xffffffff]-interval */
unsigned long _HOST_MT19937_genrand32_int32(void)
{
    unsigned long y;
    static unsigned long mag01[2]={0x0UL, _HOST_MT19937_32_MATRIX_A};
    /* mag01[x] = x * _HOST_MT19937_32_MATRIX_A  for x=0,1 */

    if (_HOST_MT19937_32_mti >= _HOST_MT19937_32_N) { /* generate _HOST_MT19937_32_N words at one time */
        int kk;

        if (_HOST_MT19937_32_mti == _HOST_MT19937_32_N+1)   /* if _HOST_MT19937_init_genrand32() has not been called, */
            _HOST_MT19937_init_genrand32(5489UL); /* a default initial seed is used */

        for (kk=0;kk<_HOST_MT19937_32_N-_HOST_MT19937_32_M;kk++) {
            y = (_HOST_MT19937_32_mt[kk]&_HOST_MT19937_32_UPPER_MASK)|(_HOST_MT19937_32_mt[kk+1]&_HOST_MT19937_32_LOWER_MASK);
            _HOST_MT19937_32_mt[kk] = _HOST_MT19937_32_mt[kk+_HOST_MT19937_32_M] ^ (y >> 1) ^ mag01[y & 0x1UL];
        }
        for (;kk<_HOST_MT19937_32_N-1;kk++) {
            y = (_HOST_MT19937_32_mt[kk]&_HOST_MT19937_32_UPPER_MASK)|(_HOST_MT19937_32_mt[kk+1]&_HOST_MT19937_32_LOWER_MASK);
            _HOST_MT19937_32_mt[kk] = _HOST_MT19937_32_mt[kk+(_HOST_MT19937_32_M-_HOST_MT19937_32_N)] ^ (y >> 1) ^ mag01[y & 0x1UL];
        }
        y = (_HOST_MT19937_32_mt[_HOST_MT19937_32_N-1]&_HOST_MT19937_32_UPPER_MASK)|(_HOST_MT19937_32_mt[0]&_HOST_MT19937_32_LOWER_MASK);
        _HOST_MT19937_32_mt[_HOST_MT19937_32_N-1] = _HOST_MT19937_32_mt[_HOST_MT19937_32_M-1] ^ (y >> 1) ^ mag01[y & 0x1UL];

        _HOST_MT19937_32_mti = 0;
    }
  
    y = _HOST_MT19937_32_mt[_HOST_MT19937_32_mti++];

    /* Tempering */
    y ^= (y >> 11);
    y ^= (y << 7) & 0x9d2c5680UL;
    y ^= (y << 15) & 0xefc60000UL;
    y ^= (y >> 18);

    return y;
}

/* generates a random number on [0,0x7fffffff]-interval */
long _HOST_MT19937_genrand32_int31(void)
{
    return (long)(_HOST_MT19937_genrand32_int32()>>1);
}

/* generates a random number on [0,1]-real-interval */
double _HOST_MT19937_genrand32_real1(void)
{
    return _HOST_MT19937_genrand32_int32()*(1.0/4294967295.0); 
    /* divided by 2^32-1 */ 
}

/* generates a random number on [0,1)-real-interval */
double _HOST_MT19937_genrand32_real2(void)
{
    return _HOST_MT19937_genrand32_int32()*(1.0/4294967296.0); 
    /* divided by 2^32 */
}

/* generates a random number on (0,1)-real-interval */
double _HOST_MT19937_genrand32_real3(void)
{
    return (((double)_HOST_MT19937_genrand32_int32()) + 0.5)*(1.0/4294967296.0); 
    /* divided by 2^32 */
}

/* generates a random number on [0,1) with 53-bit resolution*/
double _HOST_MT19937_genrand32_res53(void) 
{ 
    unsigned long a=_HOST_MT19937_genrand32_int32()>>5, b=_HOST_MT19937_genrand32_int32()>>6; 
    return(a*67108864.0+b)*(1.0/9007199254740992.0); 
} 

/* generates a random number for standard normal distribution: Box-Muller */
double _HOST_MT19937_genrand32_normal(void) {
    if (_HOST_MT19937_genrand32_isNormalRNGenerated) {
        _HOST_MT19937_genrand32_isNormalRNGenerated = 0;
        return _HOST_MT19937_genrand32_preGeneratedRN;
    } else {
        double x, y, r;
        do {
            x = 2.0 * _HOST_MT19937_genrand32_real1() - 1.0;
            y = 2.0 * _HOST_MT19937_genrand32_real1() - 1.0;
            r = x * x + y * y;
        } while (r >= 1.0 || r == 0.0);
        r = sqrt(-2.0 * log(r) / r);
        _HOST_MT19937_genrand32_preGeneratedRN = r * y;
        _HOST_MT19937_genrand32_isNormalRNGenerated = 1;
        return r * x;
    }
}
