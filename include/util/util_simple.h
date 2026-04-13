#ifndef _HNAF_UTIL_SIMPLE_H_
#define _HNAF_UTIL_SIMPLE_H_

/**
 * @brief util_simple.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief global simple utils
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

// compile flag: compile on HETEROGENEOUS SW
// #define __CC_HETERO__

#define __HNAF_VERSION__ "1.0.0.0"
// #include <math.h>
// #include <complex.h>

// #ifndef _FLAG_DCMPLX_DEFINED_
// #define _FLAG_DCMPLX_DEFINED_
// typedef double complex dcmplx;
// #endif // _FLAG_DCMPLX_DEFINED_

/**
 * @brief Math constants
 * 
 */

#define _PI 3.14159265358979323846264338327950288

/**
 * @brief Default seed
 * 
 */

#define _DEFAULT_SEED 79524840

/**
 * @brief Deallocate and reset ptr to NULL
 * 
 */

#define _SAFE_FREE(ptr) if ((ptr) != NULL) {free((ptr)); (ptr) = NULL;}
#define __SAFE_FREE_PRINT(ptr) if ((ptr) != NULL) {printf(_TOOL_STR(ptr));printf(" %p\n",(ptr));free((ptr)); (ptr) = NULL;} else {printf(_TOOL_STR(ptr));printf(" is NULL.\n");}
#define _SAFE_FREE_PRINT(ptr) __SAFE_FREE_PRINT(ptr)
#define _SAFE_MALLOC_HOST_(ptr,rettype,num,size) \
    ptr = (rettype*)malloc((num)*(size)); \
    if(ptr == NULL) { \
        printf("[ERROR] %s is not allocated on host.\n", _TOOL_STR(ptr)); \
        exit(1); \
    }
#define _SAFE_MALLOC_HOST_P_(ptr,rettype,num,size) \
    ptr = (rettype)malloc((num)*(size)); \
    if(ptr == NULL) { \
        printf("[ERROR] %s is not allocated on host.\n", _TOOL_STR(ptr)); \
        exit(1); \
    }
#define _SAFE_MALLOC_DEVICE_(ptr,rettype,num,size) \
    ptr = (rettype*)malloc((num)*(size)); \
    if(ptr == NULL) { \
        printf("[ERROR] %s is not allocated on device.\n", _TOOL_STR(ptr)); \
        exit(1); \
    }
#define _SAFE_MALLOC_DEVICE_P_(ptr,rettype,num,size) \
    ptr = (rettype)malloc((num)*(size)); \
    if(ptr == NULL) { \
        printf("[ERROR] %s is not allocated on device.\n", _TOOL_STR(ptr)); \
        exit(1); \
    }

/**
 * @brief Tool macros
 * 
 */

#define __TOOL_CONTACT(x,y) x##y
#define _TOOL_CONTACT(x,y) __TOOL_CONTACT(x,y)
#define __TOOL_STR(x) #x
#define _TOOL_STR(x) __TOOL_STR(x)

#ifndef __CC_HETERO__
#define __DEVICE_FUNCTION(fun) fun
#else // __CC_HETERO__
#define __DEVICE_FUNCTION(fun) _TOOL_CONTACT(slave_,fun)
#endif // __CC_HETERO__

/**
 * platform-specified compiler prefixes on symbols
 * .. on heterogeneous platforms
 * 
 * Some heterogeneous platforms uses different sets of compilers
 * .. to distinguish symbols on host/device, with different prefixes.
 * For example, compiler A on host:
 * host_utility -> compiled symbol: host_utility
 * compiler B on device (with everything has a "DEVICE_" by default):
 * device_utility -> compiled symbol: DEVICE_device_utility
 * Cross/hybrid-linkage by compiler C on host:
 * host_utility: Found!
 * device_utility: Not found! The correct name by C is "DEVICE_device_utility".
 * 
 * As a result, we have to use a macro wrapper to solve the calling problem
 * .. especially when we use function pointers of device functions ON HOST.
 * 
 * on SWOL
 * extern void SLAVE_FUN(A)();
 * 
 * EXPANDS TO...
 *   # 3 "01-SLAVE_FUN_EXPAND.c"
 *   extern void 
 *   # 3 "01-SLAVE_FUN_EXPAND.c" 3 4
 *           slave_A
 *   # 3 "01-SLAVE_FUN_EXPAND.c"
 *                                   ();
 * 
 */

#define _DEVICE_FUNCTION(fun) __DEVICE_FUNCTION(fun)

/**
 * @brief Label for representation
 * 
 */

#define _REPRESENTATION_DIABATIC 0
#define _REPRESENTATION_ADIABATIC 1
#define _REPRESENTATION_NONADC_DIABATIC 2


// //  * @dyk
// //  * Do you know? The colors of the hNaF logo are from the representing colors
// //  *  of the girl metal band "Ave Mujica". The author is a big fan of them.
// //  * 

#endif // _HNAF_UTIL_SIMPLE_H_