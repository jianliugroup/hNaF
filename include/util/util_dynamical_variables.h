#ifndef _HNAF_UTILS_DYNAMICAL_VARIABLES_H_
#define _HNAF_UTILS_DYNAMICAL_VARIABLES_H_

/**
 * @file util_dynamical_variables.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the dynamics variables and corresponding utils
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#include "util_simple.h"

/**
 * @brief defines the necessary variables in the dynamics procedure.
 *  
 */
struct dynamical_variables {
    
    /**
     * Number of electronic states (must be no less than 1)
     */
    int nF;

    /**
     * Number of nuclear DOFs
     */
    int nN;

    /**
     * MPI rank of the current process
     */
    int MPI_rank;

    /**
     * Index of the current device (for heterogeneous computing)
     */
    int deviceIndex;
    
    /**
     * Number of devices per host (for heterogeneous computing)
     */
    int ndph;

    /**
     * Index of the current initial condition in the current batch
     */
    int icIndex;

    /**
     * Thread private array of nuclear mass of length nN. Usually copied from system struct.
     */
    double* locNuclearMass;

    /**
     * Thread rivate array of nuclear coordinates of length nN. Initialized from nic_initializer.
     */
    double* locNuclearX;
    
    /**
     * Thread private array of nuclear momentum of length nN. Initialized from nic_initializer.
     */
    double* locNuclearP;
    
    /**
     * Thread private array of nuclear force of length nN.
     */
    double* locNuclearForce;
    
    /**
     * Thread private array of diabatic potential matrix of length nF*nF.
     */
    dcmplx* locdiabPotential;
    
    /**
     * Thread private array of gradients of diabatic potential matrix of length nF*nF*nN.
     */
    dcmplx* locdiabdV;
    
    /**
     * Thread private array of diabatic electronic coefficients of length nF. Initialized from eic_initializer.
     */
    dcmplx* locdiabElectronicg;

    /**
     * Thread private array of adiabatic electronic coefficients of length nF. Initialized from eic_initializer.
     */
    dcmplx* locadiaElectronicg;
    
    /**
     * Thread private array of adiabatic potential of length nF.
     */
    double* locadiaPotential;

    /**
     * Thread private array of gradient of adiabatic potential energy of length nF*nN.
     */
    double* locadiadV;
    
    /**
     * Thread private array of the vector nonadiabatic coupling of length nF*nF*nN.
     */
    dcmplx* locNADC1;
    
    /**
     * Thread private array of the diabatic-to-adiabatic transformation matrix of the previous step, of length nF*nF.
     */
    dcmplx* locAdiaTransformMemory;

    /**
     * Thread private scalar weight of initial condition, calculated from eic_initializer.
     */
    dcmplx* loc_initial_condition_weight;

    /**
     * Thread private array of auxiliary initial condition weight of size <name>_size, calculated from tcfs.
     */
    dcmplx* loc_auxiliary_initial_condition_weight;

    /**
     * Length of auxiliary initial condition weight.
     */
    int loc_auxiliary_initial_condition_weight_size;

    /**
     * Thread private array of the diabatic-to-adiabatic transformation matrix of this step, of size nF*nF. 
     */
    dcmplx* locAdiaTransform;
    
    /**
     * Thread private array of diabatic electronic commutator variables of length nF*nF. Initialized from eic_initializer.
     */
    dcmplx* locdiabElectronicCVg;
    
    /**
     * Thread private array of adiabatic electronic commutator variables of length nF*nF. Initialized from eic_initializer.
     */
    dcmplx* locadiaElectronicCVg;
    
    /**
     * Thread private array of signs of the electronic commutator variables of length nF. Initialized from eic_initializer.
     */
    double* locElectronicCVs;

    /**
     * Thread private conservations.
     */
    double locConservation;

    /**
     * Thread private active state.
     */
    int locActiveState;
    
};

/**
 * @brief allocates memory for a dynamical variable on device
 * 
 * @param[out] dynvar pointer to the allocated dynamical variable struct
 * @param[in] setup pointer to the setup struct
 * @param[in] system pointer to the system struct
 */
void device_dynamical_variables_allocator(
    void* dynvar,
    void* setup,
    void* system
);

/**
 * @brief allocates memory for a dynamical variable on device, and copies a referred dynamical variable
 * 
 * @param[in] dynvar pointer to the dynamical variable struct to be copied
 * @param[in] setup pointer to the setup struct
 * @param[in] system pointer to the system struct
 * 
 * @return void* pointer to the allocated and copied dynamical variable struct
 */
void* device_dynamical_variables_copyallocator(
    void* dynvar_src,
    void* setup,
    void* system
);

/**
 * @brief copies a referred dynamical variable to another dynamical variable struct
 * 
 * @param[in] dynvar_src pointer to the dynamical variable struct to be copied
 * @param[in] dynvar_dst pointer to the destination dynamical variable struct
 * @param[in] setup pointer to the setup struct
 * @param[in] system pointer to the system struct
 * 
 */
void device_dynamical_variables_copier(
    void* dynvar_src,
    void* dynvar_dst,
    void* setup,
    void* system
);

/**
 * @brief deallocates a dynamical variable struct on device
 * 
 * @param[in] tcf pointer to the dynamical variable struct to be deallocated
 */
void device_dynamical_variables_deallocator(
    void* dynvar
);

#endif // _HNAF_UTILS_DYNAMICAL_VARIABLES_H_