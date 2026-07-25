#ifndef _HNAF_TEMPLATE_SYSTEM_H_
#define _HNAF_TEMPLATE_SYSTEM_H_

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
 * @brief defines the necessary information of a template system
 * 
 */
struct template_system {
    
    int nN;                                     // number of modes
    int nF;                                     // number of electronic states

    double* nuclearMass;                        // nuclear mass

    // ! Here I just keep a template force field, but this is not necessary if you do not add any existing function.
    void (*template_force_field)(
        void* system,
        double* locNuclearX,
        double* locNuclearP,
        dcmplx* locdiabPotential,
        dcmplx* locdiabdV,
        double* locadiaPotential,
        double* locadiadV,
        dcmplx* locNADC1
    );                                          // template force field defined by a functional pointer. Selected in the parser.
    
};

/**
 * @brief allocates memory for a template system struct on host
 * 
 * @return void*    pointer to the template system struct
 */
void* host_template_system_allocator();

/**
 * @brief parses a sys file and writes the corresponding information to a template system struct
 * 
 * @param[in] system_file   path to the nic file
 * @param[in] setup         pointer to the setup struct
 * @param[out] system        pointer to the system struct
 * @param[in] flag_print     flag for printing outputs. 0 for no printing, 1 for printing.
 */
void host_template_system_parser(
    char* system_file,
    void* setup,
    void* template_system,
    int flag_print
);

/**
 * @brief deallocates a template system struct on host
 * 
 * @param[out] system        pointer to the template system struct to be deallocated
 */
void host_template_system_deallocator(
    void* system
);

/**
 * @brief broadcasts the information of a template system struct from source to destination on host
 * 
 * @param[in] system_src    pointer to the source template system struct
 * @param[out] system_dst    pointer to the destination template system struct
 */
void* _DEVICE_FUNCTION(device_template_system_allocator)();

/**
 * @brief broadcasts the information of a template system struct from source to destination on device
 * 
 * @param[in] system_src    pointer to the source template system struct
 * @param[out] system_dst    pointer to the destination template system struct
 */
void host_template_system_broadcaster(
    void* system_src,
    void* system_dst
);

/**
 * @brief allocates memory for a template system struct on device
 * 
 * @return void*    pointer to the template system struct
 */
void _DEVICE_FUNCTION(device_template_system_broadcaster)(
    void* system_src,
    void* system_dst
);

/**
 * @brief deallocates a template system struct on device
 * 
 * @param[out] system        pointer to the template system struct to be deallocated
 */
void _DEVICE_FUNCTION(device_template_system_deallocator)(
    void* system
);

/**
 * @brief generates the potential and force matrix of a template system struct
 * 
 * @param[in] system        pointer to the template system struct
 * @param[in] locNuclearX   pointer to the nuclear coordinates (NULL)
 * @param[in] locNuclearP   pointer to the nuclear momentums (NULL)
 * @param[out] locdiabPotential  pointer to the electronic hamiltonian V (F*F)
 * @param[out] locdiabdV     pointer to the coordinate gradient of V (NULL)
 * @param[out] locadiaPotential  pointer to the adiabatic PES E (NULL)
 * @param[out] locadiadV     pointer to the coordinate gradient of E (NULL)
 * @param[out] locNADC1      pointer to the 1st nonadiabatic coupling (NULL)
 */
void _DEVICE_FUNCTION(device_template_system_force_field)(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
);

/**
 * @brief returns the nuclear harmonic oscillators frequency of a template system on host
 * 
 * @param[in] system pointer to the template system struct
 * @return frequencies of nuclear degrees of freedom (NULL)
 */
double* host_template_system_frequency(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a template system on host
 * 
 * @param[in] system pointer to the template system struct
 * @return inverse temperature of nuclear degrees of freedom (NULL)
 */
double* host_template_system_beta(
    void* system
);

/**
 * @brief returns the nuclear mass of a template system on host
 * 
 * @param[in] system pointer to the template system struct
 * @return mass of nuclear degrees of freedom (NULL)
 */
double* host_template_system_mass(
    void* system
);

/**
 * @brief returns the nuclear harmonic oscillators frequency of a template system on device
 * 
 * @param[in] system pointer to the template system struct
 * @return frequencies of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_template_system_frequency)(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a template system on device 
 * 
 * @param[in] system pointer to the template system struct
 * @return inverse temperature of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_template_system_beta)(
    void* system
);

/**
 * @brief returns the nuclear mass of a template system on device
 * 
 * @param[in] system pointer to the template system struct
 * @return mass of nuclear degrees of freedom (NULL)
 */
double* _DEVICE_FUNCTION(device_template_system_mass)(
    void* system
);

// ! Further auxiliary functions look like this...
// void _DEVICE_FUNCTION(device_template_system_force_field_SAC)(
//     void* system,
//     double* locNuclearX,
//     double* locNuclearP,
//     dcmplx* locdiabPotential,
//     dcmplx* locdiabdV,
//     double* locadiaPotential,
//     double* locadiadV,
//     dcmplx* locNADC1
// );

#endif //_HNAF_TEMPLATE_SYSTEM_H_