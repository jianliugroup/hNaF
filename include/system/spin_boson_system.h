#ifndef _HNAF_SPIN_BOSON_SYSTEM_H_
#define _HNAF_SPIN_BOSON_SYSTEM_H_

/**
 * @file spin_boson_system.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the spin-boson system
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * This file declares the struct and functions for the spin-boson system.
 * The so-called "spin-boson" systems refer to a class of models that describe a discrete-leveled system coupled to a bath of finite harmonic modes, with the couplings to be linear. Not only the spin-boson models, but the linear vibronic coupling (LVC) models for molecules and site-exciton models for light-harvesting complexes can also be described by this class of models.
 * The general Hamiltonian of this type of models can be written as
 * \f[
 * H = H_{S} + \sum^{N_b}{a=0}\left(H_{B,a} + H_{SB,a}\right)
 * \f]
 * with \f(H_S\f) to be the Hamiltonian of the discrete-leveled system, \f(H_{B,a}\f) to be the Hamiltonian of the n-th harmonic bath, and \f(H_{SB,a}\f) to be the system-bath coupling of the n-th bath. There are \f(N_b\f) baths in total.
 * The model is always defined under the diabatic representation.
 * A legal system file (.sys) should be provided in the following rules:
 *```
Number_of_electronic_states = <total number of discrete levels of the system, integer>
Number_of_nuclear_DOFs = <total number of harmonic modes, integer>
System_Hamiltonian
<Re H_S(1,1)> <Im H_S(1,1)> ... <Re H_S(1,nF)> <Im H_S(1,nF)>
...
<Re H_S(nF,1)> <Im H_S(nF,1)> ... <Re H_S(nF,nF)> <Im H_S(nF,nF)>
Number_of_baths = <total number of baths, integer>
Total_number_of_couplings = <total number of system-bath coupling elements, integer>
Total_number_of_coupled_sites = <total number of coupled sites (always = nF*nN), integer>
...
```
 * with each bath to be defined in the following rules:
 *```
Bathtype = <type of the bath, e.g., ohmic / debye / diy>
...
```
 # if `Bathtype = diy`, the frequencies and coupling coefficients are explicitly given from \f(H_{SB,a} = -\sum^{N_{c,a}}{i=1} \vert m_i\rangle\langle n_i\vert c_i \otimes \sum_j^{N_{b,a}}_{k=1} C_k R_k \f). The part of the file should be
 *```
...
Bathtype = diy
BathNDOF = <number of harmonic modes in this bath, integer, summing up equals to Number_of_nuclear_DOFs, N_{b,a} here>
Beta = <inverse temperature of this bath, double>
Frequency_list
<f_1> <f_2> ... <f_BathNDOF>
Coupling_list
<C_1> <C_2> ... <C_BathNDOF>
Number_of_couplings = <number of system-bath coupling elements in this bath in the electronic Hilbert space, integer, summing up equals to Total_number_of_couplings, N_{c,a} here>
Coupling_elements
<m_1> <n_1> ... <m_N_{c,a}> <n_N_{c,a}>
Coupling_coefficients
<Re c_1> <Im c_1> ... <Re c_{c,a}> <Im c_{c,a}>
Number_of_coupled_sites = <nF>
Coupled_sites
0 ... nF-1
...
```
 * If `Bathtype = ohmic/debye`, the frequencies and coupling coefficients are generated on-the-fly from the discretization of spectral density function. The part of the file should be
 *```
...
Bathtype = <ohmic / debye>
BathNDOF = <number of harmonic modes in this bath, integer, summing up equals to Number_of_nuclear_DOFs>
Beta = <inverse temperature of this bath, double>
<Additional parameters for the spectral density function>
...
```
 * The additional parameters for the spectral density function are
 * For `Bathtype = ohmic`
 * ```
...
Ohmic_alpha = <Kondo parameter, double>
Ohmic_omegac = <cutoff frequency, double>
...```
 * For `Bathtype = debye`
 * ```
...
Debye_lambda = <reorganization energy, double>
Debye_omegac = <cutoff frequency, double>
...```
 * Also for `Bathtype = cavity`, the frequencies and coupling coefficients are generated on-the-fly from the cavity QED model. The part of the file should be
 *```
...
Bathtype = cavity
BathNDOF = <number of harmonic modes in this bath, integer, summing up equals to Number_of_nuclear_DOFs>
Beta = <inverse temperature of this bath, double>
cavity_L = <the cavity length L, double>
cavity_r = <the position r where the molecule is located, double>
...```
 * All the above parameters can be found from literature. For more details, please refer iteratively to this reference,
 * B. Wu, B. Li, X. He, X. Cheng, J. Ren and J. Liu J. Chem. Theory Comput. 21, 8, 3775-3813 (2025)
 * 
 */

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
 * @brief defines the necessary information of a spin-boson system
 * 
 */
struct spin_boson_system {
    
    dcmplx* systemHamiltonian;                  // system Hamiltonian, nF*nF
    int nN;                                     // number of modes
    int nF;                                     // number of electronic states
    int nB;                                     // number of baths
    int nC;                                     // number of coupling elements
    int nS;                                     // number of coupled sites
    int* nNnB;                                  // number of previous modes in a bath, nB: nNnB[0] = #mode1, nNnB[1] = #mode1+#mode2 ... nNnB[nB-1] = #all modes = nN
    double* frequencyList;                      // frequency list, nN
    double* couplingList;                       // coupling strength list, nN
    double* betaList;                           // inverse temperature list, nN
    int* nCnB;                                  // number of coupling elements, nB: nCnB[0] = #coupling1, nCnB[1] = #coupling1+#coupling2 ... nCnB[nB-1] = #all couplings = nC
    int* couplingIndexList;                     // coupling index list, 2*nC.
    dcmplx* couplingCoefList;                   // coupling coefficient lists, nC
    int* nSnB;                                  // number of coupled sites, nB: nSnB[0] = #site1, nSnB[1] = #site1+#site2 ... nSnB[nB-1] = #all sites = nS
    int* siteIndexList;                         // site index list, nS

    double* nuclearMass;                        // nuclear mass

};

/**
 * @brief allocates memory for a spin-boson system struct on host
 * 
 * @return void*    pointer to the spin-boson system struct
 */
void* host_spin_boson_system_allocator();

/**
 * @brief parses a sys file and writes the corresponding information to a spin-boson system struct
 * 
 * @param[in] system_file   path to the nic file
 * @param[in] setup         pointer to the setup struct
 * @param[out] system        pointer to the system struct
 * @param[in] flag_print     flag for printing outputs. 0 for no printing, 1 for printing.
 */
void host_spin_boson_system_parser(
    char* system_file,
    void* setup,
    void* spin_boson_system,
    int flag_print
);

/**
 * @brief deallocates a spin-boson system struct on host
 * 
 * @param[out] system        pointer to the spin-boson system struct to be deallocated
 */
void host_spin_boson_system_deallocator(
    void* system
);

/**
 * @brief broadcasts the information of a spin-boson system struct from source to destination on host
 * 
 * @param[in] system_src    pointer to the source spin-boson system struct
 * @param[out] system_dst    pointer to the destination spin-boson system struct
 */
void* _DEVICE_FUNCTION(device_spin_boson_system_allocator)();

/**
 * @brief broadcasts the information of a spin-boson system struct from source to destination on device
 * 
 * @param[in] system_src    pointer to the source spin-boson system struct
 * @param[out] system_dst    pointer to the destination spin-boson system struct
 */
void host_spin_boson_system_broadcaster(
    void* system_src,
    void* system_dst
);

/**
 * @brief allocates memory for a spin-boson system struct on device
 * 
 * @return void*    pointer to the spin-boson system struct
 */
void _DEVICE_FUNCTION(device_spin_boson_system_broadcaster)(
    void* system_src,
    void* system_dst
);

/**
 * @brief deallocates a spin-boson system struct on device
 * 
 * @param[out] system        pointer to the spin-boson system struct to be deallocated
 */
void _DEVICE_FUNCTION(device_spin_boson_system_deallocator)(
    void* system
);

/**
 * @brief generates the potential and force matrix of a spin-boson system struct
 * 
 * @param[in] system        pointer to the spin-boson system struct
 * @param[in] locNuclearX   pointer to the nuclear coordinates (N)
 * @param[in] locNuclearP   pointer to the nuclear momentums (N)
 * @param[out] locdiabPotential  pointer to the electronic hamiltonian V (F*F)
 * @param[out] locdiabdV     pointer to the coordinate gradient of V (F*F*N)
 * @param[out] locadiaPotential  pointer to the adiabatic PES E (NULL)
 * @param[out] locadiadV     pointer to the coordinate gradient of E (NULL)
 * @param[out] locNADC1      pointer to the 1st nonadiabatic coupling (NULL)
 */
void _DEVICE_FUNCTION(device_spin_boson_system_force_field)(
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
 * @brief returns the nuclear harmonic oscillators frequency of a spin-boson system on host
 * 
 * @param[in] system pointer to the spin-boson system struct
 * @return frequencies of nuclear degrees of freedom (N)
 */
double* host_spin_boson_system_frequency(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a spin-boson system on host
 * 
 * @param[in] system pointer to the spin-boson system struct
 * @return inverse temperature of nuclear degrees of freedom (N)
 */
double* host_spin_boson_system_beta(
    void* system
);

/**
 * @brief returns the nuclear mass of a spin-boson system on host
 * 
 * @param[in] system pointer to the spin-boson system struct
 * @return mass of nuclear degrees of freedom (N)
 */
double* host_spin_boson_system_mass(
    void* system
);

/**
 * @brief returns the nuclear harmonic oscillators frequency of a spin-boson system on device
 * 
 * @param[in] system pointer to the spin-boson system struct
 * @return frequencies of nuclear degrees of freedom (N)
 */
double* _DEVICE_FUNCTION(device_spin_boson_system_frequency)(
    void* system
);

/**
 * @brief returns the nuclear inverse temperature of a spin-boson system on device 
 * 
 * @param[in] system pointer to the spin-boson system struct
 * @return inverse temperature of nuclear degrees of freedom (N)
 */
double* _DEVICE_FUNCTION(device_spin_boson_system_beta)(
    void* system
);

/**
 * @brief returns the nuclear mass of a spin-boson system on device
 * 
 * @param[in] system pointer to the spin-boson system struct
 * @return mass of nuclear degrees of freedom (N)
 */
double* _DEVICE_FUNCTION(device_spin_boson_system_mass)(
    void* system
);

#endif //_HNAF_SPIN_BOSON_SYSTEM_H_