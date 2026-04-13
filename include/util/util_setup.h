#ifndef _HNAF_UTIL_SETUP_H_
#define _HNAF_UTIL_SETUP_H_

/**
 * @file util_setup.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief definition of the setup struct
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include <complex.h>
#include <stdio.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

/**
 * @brief Struct defining the program setup
 * 
 */
struct setup_definition {
    
    int nicpb;                                      // number of initial conditions per batch

    int MPI_rank;                                   // MPI rank of the current process
    int ndph;                                       // number of devices per host
    int deviceIndex;                               // index of the current device
    int icIndex;                                   // index of the current initial condition in the current batch

    double timeStep;                                // time step
    int nsps;                                       // number of samples per step
    long long int nStep;                            // number of steps
    long long int nSample;                          // number of samples
    int nF;                                         // number of electronic states
    int nN;                                         // number of nuclear states
    
    int dynamicsCategory;                           // dynamics category
    int systemCategory;                             // system category
    int nuclearInitialConditionCategory;            // nuclear initial condition category
    int electronicInitialConditionCategory;         // electronic initial condition category
    int correlationFunctionCategory;                // correlation function category
 
    int dynamicsSize;                           // dynamics category
    int systemSize;                             // system category
    int nuclearInitialConditionSize;            // nuclear initial condition category
    int electronicInitialConditionSize;         // electronic initial condition category
    int* correlationFunctionSize;                // correlation function category, int[nTCFs]

    int representationSystem;                       // representation of system
    int representationDynamics;                     // representation of dynamics
    int representationDynamicsElectronic;           // representation of electronic dynamics evolution.
    int representationInitialCondition;             // representation of initial condition
    int representationSampling;                     // representation of sampling

    int switchASDiagonalSampler;                    // switch of trajectory counting estimator of diagonal matrix elements
    int switchNAFSHInitializer;                     // switch of initial active state initializer
    int switchCSDMInitializer;                      // switch of coherent decay of mixing

    int initialState;                               // setted initial state

    int flagActiveStateInitialized;                 // flag of active state initialized
    
    // int nObs;                                       // number of extra observables
    // int nObsSize;                                   // size of extra observables
    // int* nObsParam;                                 // parameters of extra observables
    // void (**device_tcfObs)(
    //     void* tcf,
    //     void* dynamical_variables,
    //     dcmplx* tcf_result
    // );                                              // array of function pointer of extra tcfObs

    void* (*host_systemAllocator)(); // system allocator
    void (*host_systemParser)(
        char* file,
        void* setup,
        void* system,
        int flag_print
    ); // function pointer of system parser
    void (*host_systemDeallocator)(
        void* system
    );              // function pointer of system deallocator
    void (*host_systemBroadcaster)(
        void* system_src,
        void* system_dst
    );            // function pointer of system broadcaster, host side
    void* (*device_systemAllocator)(); // system allocator
    void (*device_systemBroadcaster)(
        void* system_src,
        void* system_dst
    );            // function pointer of system broadcaster, device side
    void (*device_systemDeallocator)(
        void* system
    );            // function pointer of system deallocator
    void (*device_systemForceField)(
        void* system,
        double* locNuclearX,
        double* locNuclearP,
        dcmplx* locdiabPotential,
        dcmplx* locdiabdV,
        double* locadiaPotential,
        double* locadiadV,
        dcmplx* locNADC1
    );             // function pointer of system force field
    double* (*host_systemFrequency) (
        void* system
    );          // function pointer of system frequency
    double* (*host_systemBeta) (
        void* system
    );              // function pointer of system beta
    double* (*host_systemMass) (
        void* system
    );              // function pointer of system mass
    double* (*device_systemFrequency) (
        void* system
    );          // function pointer of system frequency
    double* (*device_systemBeta) (
        void* system
    );              // function pointer of system beta
    double* (*device_systemMass) (
        void* system
    );              // function pointer of system mass
    
    void* (*host_dynamicsAllocator)(); // dynamics allocator
    void (*host_dynamicsParser)(
        char* dynamics_file,
        void* setup,
        void* dynamics,
        int flag_print
    );               // function pointer of dynamics parser
    void (*host_dynamicsDeallocator)(
        void* dynamics
    );          // function pointer of dynamics deallocator
    void (*host_dynamicsBroadcaster)(
        void* dynamics_src,
        void* dynamics_dst
    );        // function pointer of dynamics broadcaster
    void* (*device_dynamicsAllocator)(); // dynamics allocator
    void (*device_dynamicsBroadcaster)(
        void* dynamics_src,
        void* dynamics_dst
    );        // function pointer of dynamics broadcaster
    void (*device_dynamicsDeallocator)(
        void* dynamics
    );          // function pointer of dynamics deallocator
    int (*device_dynamicsRun)(
        void* dynamics,
        void* setup,
        void* system,
        void* dynamical_variables,
        long long int nStep
    );          // function pointer of dynamics run

    void* (*host_nicAllocator)(); // nic allocator
    void (*host_nicParser)(
        char* nic_file,
        void* setup,
        void* system,
        void* nic,
        int flag_print
    );                  // function pointer of nic parser
    void (*host_nicDeallocator)(
        void* nic
    );                  // function pointer of nic deallocator
    void (*host_nicBroadcaster)(
        void* nic_src,
        void* nic_dst
    );                  // function pointer of nic broadcaster on host
    void* (*device_nicAllocator)(); // nic allocator
    void (*device_nicBroadcaster)(
        void* nic_src,
        void* nic_dst
    );                  // function pointer of nic broadcaster on device
    void (*device_nicDeallocator)(
        void* nic
    );                  // function pointer of nic deallocator on device
    void (*device_nicInitializer)(
        void* nic,
        void* dynamical_variables
    );                  // function pointer of nic initializer
    
    void* (*host_eicAllocator)(); // eic allocator
    void (*host_eicParser)(
        char* eic_file,
        void* setup,
        void* eic,
        int flag_print
    );  // function pointer of eic parser
    void (*host_eicDeallocator)(
        void* eic
    );          // function pointer of eic deallocator
    void (*host_eicBroadcaster)(
        void* eic_src,
        void* eic_dst
    );          // function pointer of eic broadcaster
    void* (*device_eicAllocator)(); // eic allocator
    void (*device_eicBroadcaster)(
        void* eic_src,
        void* eic_dst
    );          // function pointer of eic broadcaster
    void (*device_eicDeallocator)(
        void* eic
    );          // function pointer of eic deallocator
    void (*device_eicInitializer)(
        void* eic,
        void* dynamical_variables
    );          // function pointer of eic initializer

    int nTCFs;                                       // number of TCFs
    int* listTCFSize;                                // size of TCFs in double. int[nTCFs]: len(TCF0), len(TCF0+1), ..., len(TCF0+...+(n-1)) = totalTCFSize
    
    void* (**host_tcfAllocator)(); // tcf allocator
    void (**host_tcfParser)(
        FILE* tcf_fp,
        void* setup,
        void* tcf,
        int iTCF,
        int flag_print
    );  // function pointer of tcf parser
    void (**host_tcfDeallocator)(
        void* tcf
    );          // function pointer of tcf deallocator
    void (**host_tcfBroadcaster)(
        void* tcf_src,
        void* tcf_dst
    );          // function pointer of tcf broadcaster
    void* (**device_tcfAllocator)(); // tcf allocator
    void (**device_tcfBroadcaster)(
        void* tcf_src,
        void* tcf_dst
    );          // function pointer of tcf broadcaster
    void (**device_tcfDeallocator)(
        void* tcf
    );          // function pointer of tcf deallocator
    void (**device_tcfTCF)(
        void* tcf,
        void* dynamical_variables,
        double* tcf_result,
        void* electronic_tcf
    );          // function pointer of tcf time correlation function
    void (**device_tcfInitializer)(
        void* tcf,
        void* dynamical_variables
    );          // function pointer of tcf initializer

};

/**
 * Definition of auxiliary function pointer types
 */

typedef void* (*_Ty_host_tcfAllocator)(void);
typedef void (*_Ty_host_tcfParser)(FILE*, void*, void*, int, int);
typedef void (*_Ty_host_tcfDeallocator)(void*);
typedef void (*_Ty_host_tcfBroadcaster)(void*, void*);
typedef void* (*_Ty_device_tcfAllocator)(void);
typedef void (*_Ty_device_tcfBroadcaster)(void*, void*);
typedef void (*_Ty_device_tcfDeallocator)(void*);
typedef void (*_Ty_device_tcfTCF)(void*, void*, double*, void*);
typedef void (*_Ty_device_tcfInitializer)(void*, void*);

typedef void* (**_Ty_P_host_tcfAllocator)(void);
typedef void (**_Ty_P_host_tcfParser)(FILE*, void*, void*, int, int);
typedef void (**_Ty_P_host_tcfDeallocator)(void*);
typedef void (**_Ty_P_host_tcfBroadcaster)(void*, void*);
typedef void* (**_Ty_P_device_tcfAllocator)(void);
typedef void (**_Ty_P_device_tcfBroadcaster)(void*, void*);
typedef void (**_Ty_P_device_tcfDeallocator)(void*);
typedef void (**_Ty_P_device_tcfTCF)(void*, void*, double*, void*);
typedef void (**_Ty_P_device_tcfInitializer)(void*, void*);

/**
 * @brief Struct of communicator between host and device
 * 
 */
struct setup_communicator {
    void* setup;        // setup pointer
    void* system;       // system pointer
    void* nic;          // nic pointer
    void* eic;          // eic pointer
    void* dynamics;     // dynamics pointer
    void** tcf;          // tcf pointer
    unsigned int* seedList; // seed List
    double* results;    // results
    int MPI_rank;       // MPI_rank
};

#endif // _HNAF_UTIL_SETUP_H_