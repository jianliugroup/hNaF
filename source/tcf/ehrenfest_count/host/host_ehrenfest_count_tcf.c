/**
 * @file host_ehrenfest_count_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the ehrenfest-count tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/tcf/ehrenfest_count_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _EHRENFEST_COUNT_TCF_ ((struct ehrenfest_count_tcf*)tcf)
#define _EHRENFEST_COUNT_SETUP_ ((struct setup_definition*)setup)

void* host_ehrenfest_count_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct ehrenfest_count_tcf))
    return tcf;
}

void host_ehrenfest_count_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {
    if(flag_print) printf("------------ %d TCF phase ehrenfest_count ------------\n", iTCF);

    _EHRENFEST_COUNT_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct ehrenfest_count_tcf);
    _EHRENFEST_COUNT_TCF_->nF = _EHRENFEST_COUNT_SETUP_->nF;
    if(iTCF == 0)
        _EHRENFEST_COUNT_SETUP_->listTCFSize[iTCF] = _EHRENFEST_COUNT_SETUP_->nF*_EHRENFEST_COUNT_SETUP_->nF*2;
    else if (iTCF < 0) {
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Invalid TCF index %d\n", iTCF);
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Terminated with exit 1.\n");
        exit(1);
    } else
        _EHRENFEST_COUNT_SETUP_->listTCFSize[iTCF] = _EHRENFEST_COUNT_SETUP_->nF*_EHRENFEST_COUNT_SETUP_->nF*2 + _EHRENFEST_COUNT_SETUP_->listTCFSize[iTCF-1];

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Cannot open the file\n");
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "ehrenfest_count\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Cannot read the keyword 'ehrenfest'.\n");
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "RepresentationCorrelationFunction = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Cannot read the representation of the correlation function.\n");
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        _EHRENFEST_COUNT_SETUP_->representationSampling = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        _EHRENFEST_COUNT_SETUP_->representationSampling = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): The representation of the correlation function is not recognized.\n");
        if(flag_print) printf("[ERROR] ehrenfest_count_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _EHRENFEST_COUNT_TCF_->representation = _EHRENFEST_COUNT_SETUP_->representationSampling;
    if(flag_print) printf("RepresentationCorrelationFunction            %s\n", buffer);

    return;

}

void host_ehrenfest_count_tcf_deallocator(
    void* tcf
) {
    free(tcf); tcf = NULL;
    return;
}

void host_ehrenfest_count_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
