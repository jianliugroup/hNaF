/**
 * @file hNaF_host.c
 * @author Bingqi Li
 * @brief The main entry on host of hNaF
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__

#include <athread.h>
extern void SLAVE_FUN(kernel(void*));
#define _NUMBER_OF_DEVICES_ 64

#else // __CC_HETERO__

extern void kernel(void*);

#ifdef __CC_INTEL__

#include <omp.h>
#define _NUMBER_OF_DEVICES_ omp_get_max_threads()

#else // __CC_INTEL__

#define _NUMBER_OF_DEVICES_ 1

#endif // __CC_INTEL__

#endif // __CC_HETERO__

#include <mpi.h>

#include "../include/util.h"
#include "../include/numerical.h"
#include "../include/system.h"
#include "../include/nic.h"
#include "../include/eic.h"
#include "../include/tcf.h"

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <memory.h>
#include <math.h>
#include <complex.h>

#define __HNAF_DEBUG__
#ifdef __HNAF_DEBUG__
#define _DEBUG_PRINT_MSG(...) printf(__VA_ARGS__)
#else // __HNAF_DEBUG__
#define _DEBUG_PRINT_MSG(...)
#endif // __HNAF_DEBUG__

int main(int argc, char* argv[]) {
    
    /**
     * @brief Construct a new MPI batches
     * 
     */

    // Initialize MPI
    MPI_Init(&argc, &argv);
    
    // Get the total number of MPI processes
    int MPI_nprocs;
    MPI_Comm_size(MPI_COMM_WORLD, &MPI_nprocs);

    // Get the rank of the current MPI process
    int MPI_rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &MPI_rank);
    if(MPI_rank == 0)
        printf("[INFO] Running with %d MPI processes\n", MPI_nprocs);

    /**
     * @brief Read the settings on the 0-th root node, and the broadcast the settings to all other nodes.
     * ! WARNING ALL THE EXIT CALLS SHOULD BE CHANGED TO MPI_Abort.
     * !    The exit() function is only used in a single process.
     * !    While the MPI_Abort function is used to terminate all processes.
     */

    int nbatch;
    unsigned int seed;
    struct setup_definition setup;
    char output[256];
    void *obj_system, *obj_nic, *obj_eic, *obj_dynamics, **obj_tcf;

    // read the setup file *.sin from the 1st argument of the command line and write into setup struct, nbatch int, seed unsigned int and output char[256]
    setup_parser(
        argv[1],
        &setup,
        &nbatch,
        &seed,
        output,
        (MPI_rank == 0),
        MPI_rank,
        _NUMBER_OF_DEVICES_
    );

    if(MPI_rank == 0) {

        printf("MPI_nprocs: %d\n", MPI_nprocs);
        printf("nbatch: %d\n", nbatch);
        if(MPI_nprocs != nbatch) {
            fprintf(stderr, "[ERROR] MPI_nprocs != nbatch\n");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

    }
    
    // MPI_Barrier(MPI_COMM_WORLD);

    // if(MPI_Bcast(&setup, sizeof(struct setup_definition), MPI_BYTE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) {

    //     fprintf(stderr, "[ERROR] MPI_Bcast failed on setup\n");
    //     MPI_Abort(MPI_COMM_WORLD, 1);

    // }

    
    // if(MPI_rank == 0) {

    obj_system = setup.host_systemAllocator();
    obj_nic = setup.host_nicAllocator();
    obj_eic = setup.host_eicAllocator();
    _SAFE_MALLOC_HOST_(obj_tcf, void*, setup.nTCFs, sizeof(void*));
    for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
        obj_tcf[iTCF] = setup.host_tcfAllocator[iTCF]();
    }
    obj_dynamics = setup.host_dynamicsAllocator();

    setup.host_systemParser(argv[2], (void*)&setup, obj_system, (MPI_rank == 0));
    setup.host_nicParser(argv[3], (void*)&setup, obj_system, obj_nic, (MPI_rank == 0));
    setup.host_eicParser(argv[4], (void*)&setup, obj_eic, (MPI_rank == 0));
    setup.host_dynamicsParser(argv[5], (void*)&setup, obj_dynamics, (MPI_rank == 0));
    FILE* fp;
    fp = fopen(argv[6], "r");
    if(fp == NULL) {
        fprintf(stderr, "[ERROR] Cannot open the TCF file %s\n", argv[6]);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
        setup.host_tcfParser[iTCF](fp, (void*)&setup, obj_tcf[iTCF], iTCF, (MPI_rank == 0));
    }
    fclose(fp);

    if(MPI_rank == 0) {
        printf("------------------ Summary of TCFs ------------------\n");
        printf("nTCFs                                                %d\n", setup.nTCFs);
        printf("listTCFSize\n");
        for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
            printf("%d\t", setup.listTCFSize[iTCF]);
        } printf("\n");
    }

    if(MPI_rank == 0) {
        printf("------------------ Summary of Representations ------------------\n");
        printf("system_representation                                %d\n", setup.representationSystem);
        printf("dynamics_representation                              %d\n", setup.representationDynamics);
        printf("electronic_dynamics_representation                    %d\n", setup.representationDynamicsElectronic);
        printf("eic_representation                                    %d\n", setup.representationInitialCondition);
        printf("tcf_representation                                    %d\n", setup.representationSampling);

        // ! Check the consistency of representations: Rule 1. Adiabatic system does not provide diabatic representation.
        if(setup.representationSystem == _REPRESENTATION_ADIABATIC) {
            if(
                (setup.representationDynamics == _REPRESENTATION_DIABATIC) ||
                (setup.representationDynamics == _REPRESENTATION_NONADC_DIABATIC) ||
                (setup.representationDynamicsElectronic == _REPRESENTATION_DIABATIC) ||
                (setup.representationInitialCondition == _REPRESENTATION_DIABATIC) ||
                (setup.representationSampling == _REPRESENTATION_DIABATIC)
            ) {
                printf("[ERROR] Inconsistent representations: ADIABATIC system with something DIABATIC!\n");
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }

        // ! Check the consistency of representations: Rule 2. Adiabatic electronic dynamics does not provide NADC1.
        if(setup.representationDynamics != _REPRESENTATION_ADIABATIC) {
            if(
                setup.representationDynamicsElectronic == _REPRESENTATION_ADIABATIC
            ) {
                printf("[ERROR] Inconsistent representations: ADIABATIC electronic dynamics with a dynamics representation where NADC1 is not supported\n");
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }

    }
    // } else {

    //     obj_system = setup.host_systemAllocator();
    //     obj_nic = setup.host_nicAllocator();
    //     obj_eic = setup.host_eicAllocator();
    //     obj_dynamics = setup.host_dynamicsAllocator();
    //     obj_tcf = setup.host_tcfAllocator();

    // }

    // MPI_Barrier(MPI_COMM_WORLD);

    // if(MPI_Bcast(obj_system, setup.systemSize, MPI_BYTE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) {
    //     fprintf(stderr, "[ERROR] MPI_Bcast failed on system\n");
    //     MPI_Abort(MPI_COMM_WORLD, 1);
    // }
    // if(MPI_Bcast(obj_nic, setup.nuclearInitialConditionSize, MPI_BYTE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) {
    //     fprintf(stderr, "[ERROR] MPI_Bcast failed on nic\n");
    //     MPI_Abort(MPI_COMM_WORLD, 1);
    // }
    // if(MPI_Bcast(obj_eic, setup.electronicInitialConditionSize, MPI_BYTE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) {
    //     fprintf(stderr, "[ERROR] MPI_Bcast failed on eic\n");
    //     MPI_Abort(MPI_COMM_WORLD, 1);
    // }
    // if(MPI_Bcast(obj_dynamics, setup.dynamicsSize, MPI_BYTE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) {
    //     fprintf(stderr, "[ERROR] MPI_Bcast failed on dynamics\n");
    //     MPI_Abort(MPI_COMM_WORLD, 1);
    // }
    // if(MPI_Bcast(obj_tcf, setup.correlationFunctionSize, MPI_BYTE, 0, MPI_COMM_WORLD) != MPI_SUCCESS) {
    //     fprintf(stderr, "[ERROR] MPI_Bcast failed on tcf\n");
    //     MPI_Abort(MPI_COMM_WORLD, 1);
    // }

    /**
     * @brief RND Initialization
     * @note
     *  We use two RNGs on host: MINSTD_RAND0 and MT19937
     *  - MINSTD_RAND0 is first initialized by seed, and then updated (shifted) by MPI_rank steps.
     *  - MT19937 on each process is then initialized by the last state of MINSTD_RAND0.
     *  Then we use a single RNG on device: MINSTD_RAND0
     *  - On device, MINSTD_RAND0 is initialized by the last state of MT19937 on host.
     */

    _HOST_MINSTD_RAND0_genrand32_init((unsigned long)seed);
    for(int i = 0; i < MPI_rank; i++) {
        _HOST_MINSTD_RAND0_genrand32_int32();
    }
    _HOST_MT19937_init_genrand32(_HOST_MINSTD_RAND0_genrand32_int32());

    unsigned int* seedList;
    _SAFE_MALLOC_HOST_(seedList, unsigned int, _NUMBER_OF_DEVICES_, sizeof(unsigned int));

    for(int i = 0; i < _NUMBER_OF_DEVICES_; i++)
        seedList[i] = _HOST_MT19937_genrand32_int32();

    /**
     * @brief prepare the results zone
     * 
     */
    double* results;
    _SAFE_MALLOC_HOST_(results, double, setup.nSample*setup.listTCFSize[setup.nTCFs-1], sizeof(double)*_NUMBER_OF_DEVICES_);

    /**
     * @brief Communication with device
     * @note
     *  - We first prepare the communicator.
     *  - Then on each device we broadcast the 
     */

    struct setup_communicator communicator;
    communicator.setup = (void*)&setup;
    communicator.system = obj_system;
    communicator.nic = obj_nic;
    communicator.eic = obj_eic;
    communicator.dynamics = obj_dynamics;
    communicator.tcf = obj_tcf;
    communicator.seedList = seedList;
    communicator.results = results;
    communicator.MPI_rank = MPI_rank;

    /**
     * @brief Device paralleling zone
     * 
     */
    
    // printf("[INFO] Entering parallel region...\n");
    time_t start_t, end_t;
    time(&start_t);
    if(MPI_rank == 0)
        printf("[INFO] Timer start.\n");
    
    #ifdef __CC_HETERO__

        athread_init();
        athread_spawn(kernel, (void*)&communicator);        // ! TODO
        athread_join();
        athread_halt();

        // * definition of results
        // * double* results;
        // * _SAFE_MALLOC_HOST_(results, double, setup.nSample*setup.listTCFSize[setup.nTCFs-1], sizeof(double)*_NUMBER_OF_DEVICES_);
        // printf("[INFO] Entering MPE...\n");

        for(long long int kkk = 0; kkk < setup.nSample*setup.listTCFSize[setup.nTCFs-1]; kkk++) {
            results[kkk] /= _NUMBER_OF_DEVICES_;
        }
        for(long long int i = 1; i < _NUMBER_OF_DEVICES_; i++) {
            for(long long int kkk = 0; kkk < setup.nSample*setup.listTCFSize[setup.nTCFs-1]; kkk++) {
                results[kkk] += results[kkk+i*setup.nSample*setup.listTCFSize[setup.nTCFs-1]] / _NUMBER_OF_DEVICES_;
            }
        }
        
    #else // __CC_HETERO__ not defined. x86.
        
        kernel((void*)&communicator);        // ! TODO

    #endif // __CC_HETERO__

    MPI_Barrier(MPI_COMM_WORLD);

    time(&end_t);
    if(MPI_rank == 0)
        printf("[INFO] Timer end. Time elapsed: %ld seconds.\n", end_t-start_t);

    // printf("[INFO] Exiting parallel region...\n");

    /**
     * @brief MPI Reduce and print output
     * 
     */
    if(MPI_rank == 0) {
        printf("------------------ Results ------------------\n");
        printf("[INFO] Reducing results...\n");
    }

    double* results_all;
    _SAFE_MALLOC_HOST_(results_all, double, setup.nSample*setup.listTCFSize[setup.nTCFs-1], sizeof(double));

    if(
        MPI_Reduce(
            results,                            // void* send_data
            results_all,                        // void* recv_data
            setup.nSample*setup.listTCFSize[setup.nTCFs-1],  // int count
            MPI_DOUBLE,                         // MPI_Datatype datatype
            MPI_SUM,                            // MPI_Op op
            0,                                  // int root
            MPI_COMM_WORLD                      // MPI_Comm communicator
        ) != MPI_SUCCESS
    ) {
        fprintf(stderr, "[ERROR] MPI_Reduce failed on results\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if(MPI_rank == 0) {
        printf("[INFO] Writing results...\n");
        FILE* output_fp = fopen(output, "wb");
        if(output_fp == NULL) {
            fprintf(stderr, "[ERROR] Cannot create the output file %s\n", output);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        double currTime;
        for(int sample = 0; sample < setup.nSample; sample++) {
            currTime = sample*setup.nsps*setup.timeStep;
            fwrite(
                &currTime,
                sizeof(double),
                1,
                output_fp
            );
            for(int i = 0; i < setup.listTCFSize[setup.nTCFs-1]; i++) {
                results_all[sample*setup.listTCFSize[setup.nTCFs-1]+i] /= MPI_nprocs;
            }
            fwrite(
                results_all + sample*setup.listTCFSize[setup.nTCFs-1],
                sizeof(double),
                setup.listTCFSize[setup.nTCFs-1],
                output_fp
            );
        }
        fclose(output_fp);

        printf("[INFO] The results are written in the binary %s.\n", output);
    }

    /**
     * @brief Garbage collection
     * 
     */

    setup.host_systemDeallocator(obj_system); obj_system = NULL;
    setup.host_nicDeallocator(obj_nic);         obj_nic = NULL;
    setup.host_eicDeallocator(obj_eic);         obj_eic = NULL;
    setup.host_dynamicsDeallocator(obj_dynamics);   obj_dynamics = NULL;
    for(int iTCF = 0; iTCF < setup.nTCFs; iTCF++) {
        setup.host_tcfDeallocator[iTCF](obj_tcf[iTCF]); obj_tcf[iTCF] = NULL;
    }
    _SAFE_FREE(obj_tcf);
    host_setup_deallocator(&setup);

    _SAFE_FREE(seedList);
    _SAFE_FREE(results);
    _SAFE_FREE(results_all);

    /**
     * @brief MPI Finalize
     * 
     */
    // Finalize MPI    
    MPI_Finalize();

}