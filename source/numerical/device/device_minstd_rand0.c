/**
 * @file device_minstd_rand0.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief minstd rand0 LCG random number generator on device
 * @version 0.0.0.A
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../include/numerical/device_minstd_rand0.h"

/* state of minstd_rand0 engine */
#ifdef __CC_HETERO__
__thread unsigned long _DEVICE_MINSTD_RAND0_state;
/* The flag of a pre-generated normal random number */
__thread int _DEVICE_MINSTD_RAND0_genrand32_isNormalRNGenerated;
/* The pre-generated normal random number */
__thread double _DEVICE_MINSTD_RAND0_genrand32_preGeneratedRN;
#else // __CC_HETERO__
unsigned long long _DEVICE_MINSTD_RAND0_state;
/* The flag of a pre-generated normal random number */
int _DEVICE_MINSTD_RAND0_genrand32_isNormalRNGenerated;
/* The pre-generated normal random number */
double _DEVICE_MINSTD_RAND0_genrand32_preGeneratedRN;
#endif // __CC_HETERO__

/* set the seed of minstd_rand0 engine */
void _DEVICE_MINSTD_RAND0_genrand32_init(unsigned long seed) {
    _DEVICE_MINSTD_RAND0_state = seed;
}

/* generates a random number on [0, 2^32-1]-interval */
unsigned long _DEVICE_MINSTD_RAND0_genrand32_int32(void) {
    _DEVICE_MINSTD_RAND0_state *= _DEVICE_MINSTD_RAND0_A;
    _DEVICE_MINSTD_RAND0_state += _DEVICE_MINSTD_RAND0_C;
    _DEVICE_MINSTD_RAND0_state %= _DEVICE_MINSTD_RAND0_M;
    return _DEVICE_MINSTD_RAND0_state;
}

/* generates a random number on [0, 2^64-1]-interval */
unsigned long long _DEVICE_MINSTD_RAND0_genrand32_int64(void) {
    return (unsigned long long)(
        ((unsigned long long)_DEVICE_MINSTD_RAND0_genrand32_int32() << 32)
        + (unsigned long long)_DEVICE_MINSTD_RAND0_genrand32_int32()
    );
}

/* generates a random number on [0,2^63-1]-interval */
long long _DEVICE_MINSTD_RAND0_genrand32_int63(void) {
    return (long long)(_DEVICE_MINSTD_RAND0_genrand32_int64() >> 1);
}

/* generates a random number on [0,1]-real-interval */
double _DEVICE_MINSTD_RAND0_genrand32_real64_1(void) {
    return (_DEVICE_MINSTD_RAND0_genrand32_int64() >> 11) * (1.0/9007199254740991.0);
}

/* generates a random number on [0,1)-real-interval */
double _DEVICE_MINSTD_RAND0_genrand32_real64_2(void) {
    return (_DEVICE_MINSTD_RAND0_genrand32_int64() >> 11) * (1.0/9007199254740992.0);
}

/* generates a random number on (0,1)-real-interval */
double _DEVICE_MINSTD_RAND0_genrand32_real64_3(void) {
    return ((_DEVICE_MINSTD_RAND0_genrand32_int64() >> 12) + 0.5) * (1.0/4503599627370496.0);
}

/* generates a random number on [0,0x7fffffff]-interval */
long _DEVICE_MINSTD_RAND0_genrand32_int31(void) {
    return (long)(_DEVICE_MINSTD_RAND0_genrand32_int32()>>1);
}

/* generates a random number on [0,1]-real-interval */
double _DEVICE_MINSTD_RAND0_genrand32_real1(void) {
    // return _DEVICE_MINSTD_RAND0_genrand32_int32()*(1.0/4294967295.0); 
    // /* divided by 2^32-1 */ 
    return _DEVICE_MINSTD_RAND0_genrand32_int32()*(1.0/2147483647.0);
    /* divided by 2^31-1 */
}

/* generates a random number on [0,1)-real-interval */
double _DEVICE_MINSTD_RAND0_genrand32_real2(void) {
    // return _DEVICE_MINSTD_RAND0_genrand32_int32()*(1.0/4294967296.0); 
    // /* divided by 2^32 */
    return _DEVICE_MINSTD_RAND0_genrand32_int32()*(1.0/2147483648.0);
    /* divided by 2^31 */
}

/* generates a random number on (0,1)-real-interval */
double _DEVICE_MINSTD_RAND0_genrand32_real3(void) {
    // return (((double)_DEVICE_MINSTD_RAND0_genrand32_int32()) + 0.5)*(1.0/4294967296.0); 
    /* divided by 2^32 */
    return (((double)_DEVICE_MINSTD_RAND0_genrand32_int32()) + 0.5)*(1.0/2147483648.0); 
    /* divided by 2^31 */
}

/* generates a random number on [0,1) with 53-bit resolution*/
double _DEVICE_MINSTD_RAND0_genrand32_res53(void)  { 
    unsigned long a=_DEVICE_MINSTD_RAND0_genrand32_int32()>>5, b=_DEVICE_MINSTD_RAND0_genrand32_int32()>>6; 
    return(a*67108864.0+b)*(1.0/9007199254740992.0); 
}

/* generates a random number for standard normal distribution: Box-Muller */
double _DEVICE_MINSTD_RAND0_genrand32_normal_vanillia(void) {
    if (_DEVICE_MINSTD_RAND0_genrand32_isNormalRNGenerated) {
        _DEVICE_MINSTD_RAND0_genrand32_isNormalRNGenerated = 0;
        return _DEVICE_MINSTD_RAND0_genrand32_preGeneratedRN;
    } else {
        double x, y, r;
        do {
            x = 2.0 * _DEVICE_MINSTD_RAND0_genrand32_real1() - 1.0;
            y = 2.0 * _DEVICE_MINSTD_RAND0_genrand32_real1() - 1.0;
            r = x * x + y * y;
        } while (r >= 1.0 || r == 0.0);
        r = sqrt(-2.0 * log(r) / r);
        _DEVICE_MINSTD_RAND0_genrand32_preGeneratedRN = r * y;
        _DEVICE_MINSTD_RAND0_genrand32_isNormalRNGenerated = 1;
        return r * x;
    }
}

double _DEVICE_MINSTD_RAND0_genrand32_normal(void) {
    
    double x,a,b;
    
    // to enhance numerical stability we use RNs in (0,1)-interval rather than [0,1]
    a = _DEVICE_MINSTD_RAND0_genrand32_real3();
    b = _DEVICE_MINSTD_RAND0_genrand32_real3();

    // no lock is required
    x = sqrt(-2.0 * log(a)) * cos(2.0 * _PI * b);
    return x;

}