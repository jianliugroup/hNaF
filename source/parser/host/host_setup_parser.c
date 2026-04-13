/**
 * @file host_setup_parser.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief parses the setup definition
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 * The related header is util_setup_parser.h
 */

#include "../../../include/util/util_setup_parser.h"
#include "../../../include/util/util_simple.h"

void setup_parser(
    char* setup_file,
    struct setup_definition* setup,
    int* nbatch,
    unsigned int* seed,
    char* output,
    int flag_print,
    int MPI_rank,
    int ndph
) {

    if(flag_print) printf("=========== hNaF-NaD V%s ===========\n", __HNAF_VERSION__);
    if(flag_print) printf("---------------- Setup phase ----------------\n");

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // auxiliary variables
    double tottime;

    // /**
    //  * @brief Read the setup part into host global variables...
    //  * @note Variable list
    //  * - [INIT IN SETUP] int host_nbatch                            number of batches
    //  * - [DEPRECATED] int host_nic                               number of total initial conditions (derived)
    //  * - [DEPRECATED] double tottime                        total time
    //  * - [?] dcmplx* host_initialDensityMatrix          initial density matrix
    //  * - [?] double* host_nuclearMass                   nuclear mass
    //  * - [?] dcmplx* host_ElectronicEstimatorMemory     memory of electronic estimator (init)
    //  * - [?] dcmplx* host_initial_condition_weight      initial condition weight (init)
    //  * - [?] unsigned int host_seed                     seed for host random number generator
    //  * - [PARTIALLY INIT IN SETUP] struct global_setup_definition host_setup  struct for transferring general parameters
    //  *   - [INIT IN SETUP] int nicpb                                 number of initial conditions per batch
    //  *   - [INIT IN SETUP] double timeStep                           time step
    //  *   - [INIT IN SETUP] int nsps                                  number of steps per sample
    //  *   - [INIT IN SETUP] long long int nStep                       number of steps
    //  *   - [INIT IN SETUP] long long int nSample                     number of samples
    //  *   - [POSTPONED] int nF                                    number of electronic states
    //  *   - [POSTPONED] int nN                                    number of nuclear DOFs
    //  *   - [INIT IN SETUP] int dynamicsCategory                      dynamics category
    //  *   - [INIT IN SETUP] int systemCategory                        system category
    //  *   - [INIT IN SETUP] int nuclearInitialConditionCategory       nuclear initial condition category
    //  *   - [INIT IN SETUP] int electronicInitialConditionCategory    electronic initial condition category
    //  *   - [INIT IN SETUP] int correlationFunctionCategory           correlation function category
    //  *   - [POSTPONED] int representationSystem                  representation of system
    //  *   - [POSTPONED] int representationDynamics                representation of dynamics
    //  *   - [POSTPONED] int representationInitialCondition        representation of initial condition
    //  *   - [POSTPONED] int representationCorrelationFunction     representation of correlation function
    //  *   - [POSTPONED] int switchASDiagonalSampler               switch of trajectory counting estimator of diagonal matrix elements
    //  *   - [POSTPONED] int switchNAFSHInitializer                switch of initial active state initializer
    //  *   - [POSTPONED] int switchCSDMInitializer                 switch of coherent decay of mixing
    //  *   - [POSTPONED] int initialState                          initial state
    //  */

    fp = fopen(setup_file, "r");
    if(!fp) {
        printf("[ERROR] setup_parser(): Cannot open the setup file %s.\n", setup_file);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "Title = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the title with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Title                                      %s\n", buffer);
    
    signalRead = fscanf(fp, "Output = %s\n", output);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the output with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Output                                     %s\n", output);

    signalRead = fscanf(fp, "Number_of_initial_conditions_per_batch = %d\n", &(setup->nicpb));
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the number of initial conditions per batch with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_initial_conditions_per_batch     %d\n", setup->nicpb);

    signalRead = fscanf(fp, "Number_of_batches = %d\n", nbatch);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the number of batches with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_batches                          %d\n",*nbatch);

    setup->MPI_rank = MPI_rank;
    setup->ndph = ndph;
    if(flag_print) printf("Number_of_devices_per_host                 %d\n", ndph);
    
    int host_nic = setup->nicpb * (*nbatch);
    if(flag_print) printf("Number_of_trajectories                     %d\n",host_nic);

    signalRead = fscanf(fp, "RNG_seed = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the seed for random number generator with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("RNG_seed                                   %s\n", buffer);
    if(strncmp("random", buffer, 6) == 0) {
        *seed = (unsigned int)time(NULL);
    } else if(strncmp("fixed", buffer, 5) == 0) {
        *seed = _DEFAULT_SEED;
    } else {
        signalRead = atoi(buffer);
        if(signalRead == 0) {
            printf("[ERROR] setup_parser(): Cannot read the seed for random number generator. The initial seed cannot be 0.\n");
            printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        *seed = (unsigned int)signalRead;
    }
    if(flag_print) printf("RNG_seed_used                              %u\n", *seed);

    signalRead = fscanf(fp, "Total_time = %lf\n", &tottime);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the total time with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Total_time                                 %le\n", tottime);

    signalRead = fscanf(fp, "Time_step = %lf\n", &(setup->timeStep));
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the time step with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Time_step                                  %le\n", setup->timeStep);

    signalRead = fscanf(fp, "Number_of_steps_per_sample = %d\n", &(setup->nsps));
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the number of samples per step with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_steps_per_sample                 %d\n", setup->nsps);

    setup->nStep = (long long int)(tottime/setup->timeStep) + setup->nsps;
    if(flag_print) printf("Number_of_steps                            %lld\n", setup->nStep);

    setup->nSample = (long long int)(setup->nStep/setup->nsps) + 1;
    if(flag_print) printf("Number_of_samples                          %lld\n", setup->nSample);

    signalRead = fscanf(fp, "System_category = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the system category with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("System_category                            %s\n", buffer);
    setup->systemCategory = systemCategory_factory(buffer, setup);
    if(setup->systemCategory == -1) {
        printf("[ERROR] setup_parser(): The system category is not recognized.\n");
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("System_category_index                      %d\n", setup->systemCategory);

    signalRead = fscanf(fp, "Nuclear_initial_condition_category = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the nuclear initial condition category with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Nuclear_initial_condition_category         %s\n", buffer);
    setup->nuclearInitialConditionCategory = nuclearInitialConditionCategory_factory(buffer, setup);
    if(setup->nuclearInitialConditionCategory == -1) {
        printf("[ERROR] setup_parser(): The nuclear initial condition category is not recognized.\n");
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Nuclear_initial_condition_category_index   %d\n", setup->nuclearInitialConditionCategory);

    signalRead = fscanf(fp, "Dynamics_category = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the dynamics category with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Dynamics_category                          %s\n", buffer);
    setup->dynamicsCategory = dynamicsCategory_factory(buffer, setup);
    if(setup->dynamicsCategory == -1) {
        printf("[ERROR] setup_parser(): The dynamics category is not recognized.\n");
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Dynamics_category_index                    %d\n", setup->dynamicsCategory);

    signalRead = fscanf(fp, "Electronic_initial_condition_category = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the electronic initial condition category with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Electronic_initial_condition_category      %s\n", buffer);
    setup->electronicInitialConditionCategory = electronicInitialConditionCategory_factory(buffer, setup);
    if(setup->electronicInitialConditionCategory == -1) {
        printf("[ERROR] setup_parser(): The electronic initial condition category is not recognized.\n");
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("EIC_index                                  %d\n", setup->electronicInitialConditionCategory);
    
    signalRead = fscanf(fp, "Number_of_TCFs = %d\n", &(setup->nTCFs));
    if(signalRead != 1) {
        printf("[ERROR] setup_parser(): Cannot read the number of TCFs with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_TCFs                             %d\n", setup->nTCFs);
    // Initialize listTCFSize and the corresponding function pointer arrays
    _SAFE_MALLOC_HOST_(setup->correlationFunctionSize,int,setup->nTCFs,sizeof(int));
    _SAFE_MALLOC_HOST_(setup->listTCFSize,int,setup->nTCFs,sizeof(int));
    _SAFE_MALLOC_HOST_(setup->host_tcfAllocator,_Ty_host_tcfAllocator,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_HOST_(setup->host_tcfParser,_Ty_host_tcfParser,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_HOST_(setup->host_tcfDeallocator,_Ty_host_tcfDeallocator,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_HOST_(setup->host_tcfBroadcaster,_Ty_host_tcfBroadcaster,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup->device_tcfAllocator,_Ty_device_tcfAllocator,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup->device_tcfBroadcaster,_Ty_device_tcfBroadcaster,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup->device_tcfDeallocator,_Ty_device_tcfDeallocator,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup->device_tcfTCF,_Ty_device_tcfTCF,setup->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup->device_tcfInitializer,_Ty_device_tcfInitializer,setup->nTCFs,sizeof(void*));

    signalRead = fscanf(fp, "Correlation_function_category_list\n");
    if(signalRead != 0) {
        printf("[ERROR] setup_parser(): Cannot read the correlation function category list title with signalRead %d.\n", signalRead);
        printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    for(int iTCF = 0; iTCF < setup->nTCFs; iTCF++) {
        signalRead = fscanf(fp, "Correlation_function_category = %s\n", buffer);
        if(signalRead != 1) {
            printf("[ERROR] setup_parser(): Cannot read the TCF %d with signalRead %d.\n", iTCF, signalRead);
            printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("TCF_%d                                      %s\n", iTCF, buffer);
        setup->listTCFSize[iTCF] = correlationFunctionCategory_factory(buffer, setup, iTCF);
        if(setup->listTCFSize[iTCF] == -1) {
            printf("[ERROR] setup_parser(): The TCF %d is not recognized.\n", iTCF);
            printf("[ERROR] setup_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("TCF_%d_index                                %d\n", iTCF, setup->listTCFSize[iTCF]);
    }

    fclose(fp);

    return;
}

void host_setup_deallocator(struct setup_definition* setup) {

    _SAFE_FREE(setup->correlationFunctionSize);
    _SAFE_FREE(setup->listTCFSize);
    _SAFE_FREE(setup->host_tcfAllocator);
    _SAFE_FREE(setup->host_tcfParser);
    _SAFE_FREE(setup->host_tcfDeallocator);
    _SAFE_FREE(setup->host_tcfBroadcaster);
    _SAFE_FREE(setup->device_tcfAllocator);
    _SAFE_FREE(setup->device_tcfBroadcaster);
    _SAFE_FREE(setup->device_tcfDeallocator);
    _SAFE_FREE(setup->device_tcfTCF);
    _SAFE_FREE(setup->device_tcfInitializer);
    
    return;

}

void host_setup_broadcaster(struct setup_definition* setup_src, struct setup_definition* setup_dst) {

    // Nothing is required to be done here in our tested programs, but a placeholder is left for future extensions.

    return;

}
