/**
 * @file host_nuclear_theta_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the nuclear_theta tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/nuclear_theta_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _NUCLEAR_THETA_TCF_ ((struct nuclear_theta_tcf*)tcf)
#define _NUCLEAR_THETA_SETUP_ ((struct setup_definition*)setup)

void* host_nuclear_theta_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct nuclear_theta_tcf));
    return tcf;
}

void host_nuclear_theta_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {
    if(flag_print) printf("------------ %d TCF phase nuclear_theta ------------\n", iTCF);

    _NUCLEAR_THETA_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct nuclear_theta_tcf);

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot open the file.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "nuclear_theta\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the keyword 'nuclear_theta'.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    signalRead = fscanf(tcf_fp, "Number_of_nuclear_theta_TCFs = %d\n", &(_NUCLEAR_THETA_TCF_->ntcfs));
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the number of nuclear_theta TCFs.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_nuclear_theta_TCFs                       %d\n", _NUCLEAR_THETA_TCF_->ntcfs);

    if(iTCF == 0) {
        _NUCLEAR_THETA_SETUP_->listTCFSize[iTCF] = _NUCLEAR_THETA_TCF_->ntcfs;
    } else if (iTCF < 0) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): iTCF is less than 0.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        _NUCLEAR_THETA_SETUP_->listTCFSize[iTCF] = _NUCLEAR_THETA_SETUP_->listTCFSize[iTCF-1] + _NUCLEAR_THETA_TCF_->ntcfs;
    }

    _SAFE_MALLOC_HOST_(_NUCLEAR_THETA_TCF_->list_category, int, _NUCLEAR_THETA_TCF_->ntcfs, sizeof(int));
    _SAFE_MALLOC_HOST_(_NUCLEAR_THETA_TCF_->list_mode, int, _NUCLEAR_THETA_TCF_->ntcfs, sizeof(int));
    _SAFE_MALLOC_HOST_(_NUCLEAR_THETA_TCF_->list_theta, double, _NUCLEAR_THETA_TCF_->ntcfs, sizeof(double));
    _SAFE_MALLOC_HOST_(_NUCLEAR_THETA_TCF_->list_state, int, _NUCLEAR_THETA_TCF_->ntcfs, sizeof(int));

    // we have to diy different categories.
    signalRead = fscanf(tcf_fp,"Category_list\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the category list.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
        signalRead = fscanf(tcf_fp, "%d ", &(_NUCLEAR_THETA_TCF_->list_category[i]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the category for nuclear_theta TCF %d.\n",i);
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    }
    if(flag_print) {
        if(flag_print) printf("Category_list\n");
        for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
            if(flag_print) printf("%d ", _NUCLEAR_THETA_TCF_->list_category[i]);
        } printf("\n");
        for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
            if(
                (_NUCLEAR_THETA_TCF_->list_category[i] != 1) &&
                (_NUCLEAR_THETA_TCF_->list_category[i] != 2) &&
                (_NUCLEAR_THETA_TCF_->list_category[i] != -1) &&
                (_NUCLEAR_THETA_TCF_->list_category[i] != -2)
            ) {
                if(flag_print) printf("[ERROR] nuclear_theta_parser(): Invalid %d-th nuclear_theta_tcf_category %d.\n",i,_NUCLEAR_THETA_TCF_->list_category[i]);
                if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
    }

    // we have to diy different modes
    signalRead = fscanf(tcf_fp,"Mode_list\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the mode list.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
        signalRead = fscanf(tcf_fp, "%d ", &(_NUCLEAR_THETA_TCF_->list_mode[i]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the mode for nuclear_theta TCF %d.\n",i);
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if((_NUCLEAR_THETA_TCF_->list_mode[i] < 0) || (_NUCLEAR_THETA_TCF_->list_mode[i] >= _NUCLEAR_THETA_SETUP_->nN)) {
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): The mode for nuclear_theta TCF %d is out of range.\n",i);
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    }
    if(flag_print) {
        if(flag_print) printf("Mode_list\n");
        for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
            if(flag_print) printf("%d ", _NUCLEAR_THETA_TCF_->list_mode[i]);
        } printf("\n");
    }

    // we have to diy different thetas
    signalRead = fscanf(tcf_fp,"Theta_list\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the theta list.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
        signalRead = fscanf(tcf_fp, "%lf ", &(_NUCLEAR_THETA_TCF_->list_theta[i]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the theta for nuclear_theta TCF %d.\n",i);
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    }
    if(flag_print) {
        if(flag_print) printf("Theta_list\n");
        for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
            if(flag_print) printf("%+le ", _NUCLEAR_THETA_TCF_->list_theta[i]);
        } printf("\n");
    }

    // we have to diy different states
    signalRead = fscanf(tcf_fp,"State_list\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the state list.\n");
        if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
        signalRead = fscanf(tcf_fp, "%d ", &(_NUCLEAR_THETA_TCF_->list_state[i]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Cannot read the state for nuclear_theta TCF %d.\n",i);
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if((_NUCLEAR_THETA_TCF_->list_state[i] < 0) || (_NUCLEAR_THETA_TCF_->list_state[i] >= _NUCLEAR_THETA_SETUP_->nF)) {
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): The state for nuclear_theta TCF %d is out of range.\n",i);
            if(flag_print) printf("[ERROR] nuclear_theta_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    }
    if(flag_print) {
        if(flag_print) printf("State_list\n");
        for(int i = 0; i < _NUCLEAR_THETA_TCF_->ntcfs; i++) {
            if(flag_print) printf("%d ", _NUCLEAR_THETA_TCF_->list_state[i]);
        } printf("\n");
    }

    _NUCLEAR_THETA_TCF_->representationTCF = _NUCLEAR_THETA_SETUP_->representationSampling;

    return;

}

void host_nuclear_theta_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_category);
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_mode);
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_theta);
    _SAFE_FREE(_NUCLEAR_THETA_TCF_->list_state);

    free(tcf); tcf = NULL;
    return;
}

void host_nuclear_theta_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
