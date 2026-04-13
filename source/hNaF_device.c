/**
 * @file hNaF_device.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Includes the main entry on device of hNaF
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../include/util.h"
#include "../include/numerical.h"
#include "../include/system.h"
#include "../include/nic.h"
#include "../include/eic.h"
#include "../include/tcf.h"
#include "../include/dynamics/dynamics_kernel.h"

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <memory.h>
#include <math.h>
#include <complex.h>

#ifdef __CC_HETERO__
#include <slave.h>
#include <athread.h>
__uncached long lock_s;
#else // __CC_HETERO__

long lock_s;

#ifdef __CC_INTEL__
#include <omp.h>
#define _PEN (omp_get_thread_num())

extern unsigned long long _DEVICE_MINSTD_RAND0_state;
/* The flag of a pre-generated normal random number */
extern int _DEVICE_MINSTD_RAND0_genrand32_isNormalRNGenerated;
/* The pre-generated normal random number */
extern double _DEVICE_MINSTD_RAND0_genrand32_preGeneratedRN;

#else // __CC_INTEL__
#define _PEN 0
#endif // __CC_INTEL__

#endif // __CC_HETERO__

#ifdef __CC_HETERO__
#define _DEVICE_LOCK athread_lock(&lock_s)
#else // __CC_HETERO__
#define _DEVICE_LOCK
#endif // __CC_HETERO__

#ifdef __CC_HETERO__
#define _DEVICE_UNLOCK athread_unlock(&lock_s);
#else // __CC_HETERO__
#define _DEVICE_UNLOCK
#endif // __CC_HETERO__

#ifdef __CC_HETERO__
#define _DEVICE_ARRAY_SYNC athread_ssync_array()
#else // __CC_HETERO__
#define _DEVICE_ARRAY_SYNC
#endif // __CC_HETERO__

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

// #define __TOOL_TIMING__

void kernel(
    void* communicator
) {

    #ifdef __TOOL_TIMING__
    clock_t start_t, end_t;
    #define _START_TIMER_ start_t = clock();
    #define _END_TIMER_ end_t = clock(); printf("[INFO] CPE %d: Time elapsed: %f seconds\n", _PEN, (double)(end_t - start_t) / CLOCKS_PER_SEC);
    #else
    #define _START_TIMER_
    #define _END_TIMER_
    #endif // __TOOL_TIMING__

    _START_TIMER_;

    int errorSignal = 0;

    /**
     * @brief Copying related utils through communicator
     * 
     */

    struct setup_definition setup_a;
    memcpy(&setup_a, ((struct setup_communicator*)communicator)->setup, sizeof(struct setup_definition));
    device_setup_broadcaster(((struct setup_communicator*)communicator)->setup, &setup_a);

    int MPI_rank = ((struct setup_communicator*)communicator)->MPI_rank;

    /**
     * @brief Allocating & initializing results
     * 
     */

    double* results;
    _SAFE_MALLOC_DEVICE_(results, double, setup_a.nSample*setup_a.listTCFSize[setup_a.nTCFs-1], sizeof(double));
    for(long long int i = 0; i < setup_a.nSample*setup_a.listTCFSize[setup_a.nTCFs-1]; i++) {
        results[i] = 0.0;
    }

    #ifdef __CC_INTEL__
    #pragma omp parallel for
    for(int ic = 0; ic < setup_a.nicpb; ic++) {
    #endif // __CC_INTEL__

    struct setup_definition setup;
    memcpy(&setup, &setup_a, sizeof(struct setup_definition));
    device_setup_broadcaster(&setup_a, &setup);

    /**
     * @brief Allocating & initializing other utils
     * 
     */

    void *system, *nic, *eic, *dynamics, **tcf;
    system = setup.device_systemAllocator();
    nic = setup.device_nicAllocator();
    eic = setup.device_eicAllocator();
    dynamics = setup.device_dynamicsAllocator();
    _SAFE_MALLOC_DEVICE_(tcf, void*, setup.nTCFs, sizeof(void*));
    for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
        tcf[iTCF] = setup.device_tcfAllocator[iTCF]();
    }

    setup.device_systemBroadcaster(((struct setup_communicator*)communicator)->system, system);
    setup.device_nicBroadcaster(((struct setup_communicator*)communicator)->nic, nic);
    setup.device_eicBroadcaster(((struct setup_communicator*)communicator)->eic, eic);
    setup.device_dynamicsBroadcaster(((struct setup_communicator*)communicator)->dynamics, dynamics);
    for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
        setup.device_tcfBroadcaster[iTCF](((struct setup_communicator*)communicator)->tcf[iTCF], tcf[iTCF]);
    }

    /**
     * @brief initializing temporal results
     * 
     */

    double* results_tmp;
    _SAFE_MALLOC_DEVICE_(results_tmp, double, setup_a.listTCFSize[setup_a.nTCFs-1], sizeof(double));
    
    /**
     * @brief Initializing RNG on device
     * 
     */

    _DEVICE_MINSTD_RAND0_genrand32_init(((struct setup_communicator*)communicator)->seedList[_PEN]);

    /**
     * @brief Allocating dynamical variables
     * 
     */

    struct dynamical_variables dynamical_variables;
    device_dynamical_variables_allocator((void*)&dynamical_variables, (void*)&setup, system);

    _END_TIMER_;

    _START_TIMER_;

    #ifndef __CC_INTEL__
    for(int ic = 0; ic < setup.nicpb; ic++) {
    #endif // __CC_INTEL__

        setup.flagActiveStateInitialized = 0;

        // ! Resetting the index of device and ic in the setup and dynamical variables
        // ! For those problematic NICs and EICs
        setup.deviceIndex = _PEN;
        setup.icIndex = ic;
        
        dynamical_variables.deviceIndex = _PEN;
        dynamical_variables.icIndex = ic;
        dynamical_variables.MPI_rank = MPI_rank;
        dynamical_variables.ndph = setup.ndph;
        
        /**
         * @brief Initializing by NIC and EIC
         * 
         */
        setup.device_nicInitializer(nic, (void*)&dynamical_variables);
        setup.device_eicInitializer(eic, (void*)&dynamical_variables);
                
        /**
         * @brief Preparing the first force field and the resulting diabatic<->adiabatic transformation
         * 
         */
        setup.device_systemForceField(
            system,
            dynamical_variables.locNuclearX,
            dynamical_variables.locNuclearP,
            dynamical_variables.locdiabPotential,
            dynamical_variables.locdiabdV,
            dynamical_variables.locadiaPotential,
            dynamical_variables.locadiadV,
            dynamical_variables.locNADC1
        );
        if(
            setup.representationSystem == _REPRESENTATION_DIABATIC
        ) {

            // ! Only the diabatic system needs the diabatic<->adiabatic transformation.
            // ! ... as the adiabatic one has no defined diabatic representation at all!

            if(setup.representationDynamics == _REPRESENTATION_ADIABATIC) {
                
                // ! Only the adiabatic dynamics needs NADC1.

                errorSignal = device_generateTransformationInit_kernel_dynamics(
                    (void*)&dynamical_variables
                );
                if(errorSignal != 0) {
                    printf("[ERROR] kernel(): device_generateTransformationInit_kernel_dynamics failed with return %d.\n",errorSignal);
                    _DEVICE_LOCK;
                    printf("[ERROR] kernel(): This corresponds to host %d device %d ic %d.\n", MPI_rank, _PEN, ic);
                    printf("[ERROR] kernel(): This failure is at the initialization phase.\n");
                    printf("[ERROR] kernel(): dumping variables...\n");
                    device_dumpDynamicalVariables((void*)&dynamical_variables);
                    _DEVICE_UNLOCK;
                    exit(1);
                }
            } else {

                // ! Otherwise...
                if(
                    (setup.representationDynamics == _REPRESENTATION_NONADC_DIABATIC) ||
                    (setup.representationInitialCondition == _REPRESENTATION_ADIABATIC) ||
                    (setup.representationSampling == _REPRESENTATION_ADIABATIC)
                    // ! Note that without an adiabatic dynamics the electronic evolution cannot be cast under an adiabatic representation.
                    // ! ... hence there is no setup.representationDynamicsElectronic == _REPRESENTATION_ADIABATIC
                ) {
                    errorSignal = device_generateTransformationInit_kernel_dynamics_nonadc(
                        (void*)&dynamical_variables
                    );
                    if(errorSignal != 0) {
                        printf("[ERROR] kernel(): device_generateTransformationInit_kernel_dynamics_nonadc failed with return %d.\n",errorSignal);
                        _DEVICE_LOCK;
                        printf("[ERROR] kernel(): This corresponds to host %d device %d ic %d.\n", MPI_rank, _PEN, ic);
                        printf("[ERROR] kernel(): This failure is at the initialization phase.\n");
                        printf("[ERROR] kernel(): dumping variables...\n");
                        device_dumpDynamicalVariables((void*)&dynamical_variables);
                        _DEVICE_UNLOCK;
                        exit(1);
                    }
                }
            }
            
        }
        
        /**
         * @brief Transform the representation of dynamics and electronic initial condition if necessary.
         *          ! The 'if necessary' is determined inside the transformation functions.
         */
        device_AdiaDiabTransformationInner_kernel_dynamics(
            (void*)&dynamical_variables,
            setup.representationInitialCondition,
            setup.representationDynamics
        );
        if(dynamical_variables.locdiabElectronicCVg != NULL) {
            if(dynamical_variables.locadiaElectronicCVg == NULL) {
                printf("[ERROR] kernel(): CPE %d: Inconsistent representation of electronic CVs.\n", _PEN);
                exit(1);
            }
            device_AdiaDiabTransformationInner_kernel_dynamics_CV(
                (void*)&dynamical_variables,
                setup.representationInitialCondition,
                setup.representationDynamics
            );
        }

        // ! Initialize TCFs
        for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
            setup.device_tcfInitializer[iTCF](
                tcf[iTCF],
                (void*)&dynamical_variables
            );
        }

        /**
         * @brief Running dynamics
         * 
         */
        // ! Initialize the rest of the dynamical variables
        errorSignal = setup.device_dynamicsRun(
            dynamics,
            (void*)&setup,
            system,
            (void*)&dynamical_variables,
            0   // 0 for initialization
        );
        if(errorSignal != 0) {
            printf("[ERROR] kernel(): device_dynamicsRun failed with return %d.\n",errorSignal);
            _DEVICE_LOCK;
            printf("[ERROR] kernel(): This corresponds to host %d device %d ic %d.\n", MPI_rank, _PEN, ic);
            printf("[ERROR] kernel(): This failure is at the initialization phase, where the device_dynamicsRun receives a time 0 for initialization.\n");
            printf("[ERROR] kernel(): dumping variables...\n");
            device_dumpDynamicalVariables((void*)&dynamical_variables);
            _DEVICE_UNLOCK;
            exit(1);
        }

        // ! The very first calculation of the TCFs
        device_AdiaDiabTransformationInner_kernel_dynamics(
            (void*)&dynamical_variables,
            setup.representationDynamics,
            setup.representationSampling
        );

            // NOTE. There is no need to transform CV in the sampling stage, as CV makes no difference in sampling.

        for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
            setup.device_tcfTCF[iTCF](
                tcf[iTCF],
                (void*)&dynamical_variables,
                results_tmp + ((iTCF==0)?0:setup.listTCFSize[iTCF-1]),   // offset
                results_tmp
            );
        }
        for(int i = 0; i < setup.listTCFSize[setup.nTCFs-1]; i++) {
            results[i] += results_tmp[i]/setup.nicpb;
        }

        for(int sample = 1; sample < setup.nSample; sample++) {
            
            errorSignal = setup.device_dynamicsRun(
                dynamics,
                (void*)&setup,
                system,
                (void*)&dynamical_variables,
                setup.nsps
            );
            if(errorSignal != 0) {
                printf("[ERROR] kernel(): device_dynamicsRun failed with return %d.\n",errorSignal);
                _DEVICE_LOCK;
                printf("[ERROR] kernel(): This corresponds to host %d device %d ic %d.\n", MPI_rank, _PEN, ic);
                printf("[ERROR] kernel(): This failure is at the dynamical phase. This is the %d-th sample.\n", sample);
                printf("[ERROR] kernel(): dumping variables...\n");
                device_dumpDynamicalVariables((void*)&dynamical_variables);
                _DEVICE_UNLOCK;
                exit(1);
            }
    
            device_AdiaDiabTransformationInner_kernel_dynamics(
                (void*)&dynamical_variables,
                setup.representationDynamics,
                setup.representationSampling
            );

            for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
                setup.device_tcfTCF[iTCF](
                    tcf[iTCF],
                    (void*)&dynamical_variables,
                    results_tmp + ((iTCF==0)?0:setup.listTCFSize[iTCF-1]),   // offset
                    results_tmp
                );
            }
            for(int i = 0; i < setup.listTCFSize[setup.nTCFs-1]; i++) {
                results[sample*setup.listTCFSize[setup.nTCFs-1]+i] += results_tmp[i]/setup.nicpb;
            }
            
        }

    #ifndef __CC_INTEL__
    }
    #endif // __CC_INTEL__

    setup.device_systemDeallocator(system); system = NULL;
    setup.device_nicDeallocator(nic);   nic = NULL;
    setup.device_eicDeallocator(eic);   eic = NULL;
    setup.device_dynamicsDeallocator(dynamics); dynamics = NULL;
    for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
        setup.device_tcfDeallocator[iTCF](tcf[iTCF]);   tcf[iTCF] = NULL;
    }
    _SAFE_FREE(tcf);

    device_dynamical_variables_deallocator((void*)&dynamical_variables);
    _SAFE_FREE(results_tmp);

    #ifdef __CC_INTEL__
    }
    #endif // __CC_INTEL__

    _END_TIMER_;

    /**
     * @brief Collecting results
     * 
     */

#ifdef __CC_HETERO__

    memcpy(
        ((struct setup_communicator*)communicator)->results + setup_a.nSample * setup_a.listTCFSize[setup_a.nTCFs-1] * _PEN,
        results,
        setup_a.nSample*setup_a.listTCFSize[setup_a.nTCFs-1]*sizeof(double)
    );

    // * DST:
    // * _SAFE_MALLOC_HOST_(results, double, setup.nSample*setup.listTCFSize[setup.nTCFs-1], sizeof(double)*_NUMBER_OF_DEVICES_);
    // * SRC:
    // * _SAFE_MALLOC_DEVICE_(results, double, setup_a.nSample*setup_a.listTCFSize[setup_a.nTCFs-1], sizeof(double));

#else // __CC_HETERO__
    
    memcpy(((struct setup_communicator*)communicator)->results, results, setup_a.nSample*setup_a.listTCFSize[setup_a.nTCFs-1]*sizeof(double));

#endif // __CC_HETERO__

    /**
     * @brief Garbage collection
     * 
     */
    
    _SAFE_FREE(results);
    device_setup_deallocator(&setup);
    device_setup_deallocator(&setup_a);

    return;
}