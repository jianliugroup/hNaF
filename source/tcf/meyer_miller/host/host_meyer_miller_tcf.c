/**
 * @file host_meyer_miller_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the meyer-miller tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/meyer_miller_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MEYER_MILLER_TCF_ ((struct meyer_miller_tcf*)tcf)
#define _MEYER_MILLER_SETUP_ ((struct setup_definition*)setup)

void* host_meyer_miller_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct meyer_miller_tcf))
    return tcf;
}

void host_meyer_miller_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {
    if(flag_print) printf("------------ %d TCF phase meyer-miller ------------\n", iTCF);

    _MEYER_MILLER_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct meyer_miller_tcf);
    _MEYER_MILLER_TCF_->nF = _MEYER_MILLER_SETUP_->nF;
    if(iTCF == 0)
        _MEYER_MILLER_SETUP_->listTCFSize[iTCF] = _MEYER_MILLER_SETUP_->nF*_MEYER_MILLER_SETUP_->nF*2;
    else if (iTCF < 0) {
        printf("[ERROR] meyer_miller_parser(): Invalid TCF index %d\n", iTCF);
        printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
        exit(1);
    } else
        _MEYER_MILLER_SETUP_->listTCFSize[iTCF] = _MEYER_MILLER_SETUP_->nF*_MEYER_MILLER_SETUP_->nF*2 + _MEYER_MILLER_SETUP_->listTCFSize[iTCF-1];

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        printf("[ERROR] meyer_miller_parser(): Cannot open the file\n");
        printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "meyer_miller\n");
    if(signalRead != 0) {
        printf("[ERROR] meyer_miller_parser(): Cannot read the keyword 'meyer_miller'.\n");
        printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "RepresentationCorrelationFunction = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] meyer_miller_parser(): Cannot read the representation of the correlation function.\n");
        printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        _MEYER_MILLER_SETUP_->representationSampling = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        _MEYER_MILLER_SETUP_->representationSampling = _REPRESENTATION_ADIABATIC;
    } else {
        printf("[ERROR] meyer_miller_parser(): The representation of the correlation function is not recognized.\n");
        printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MEYER_MILLER_TCF_->representation = _MEYER_MILLER_SETUP_->representationSampling;
    if(flag_print) printf("RepresentationCorrelationFunction            %s\n", buffer);
    
    // signalRead = fscanf(tcf_fp, "Gamma = %lf\n", &(_MEYER_MILLER_TCF_->gamma));
    // if(signalRead != 1) {
    //     printf("[ERROR] meyer_miller_parser(): Cannot read the gamma of the correlation function.\n");
    //     printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                       %lf\n", _MEYER_MILLER_TCF_->gamma);

    signalRead = fscanf(tcf_fp, "Gamma = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] meyer_miller_tcf_parser(): Cannot read the mean-field gamma\n");
        if(flag_print) printf("[ERROR] meyer_miller_tcf_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strcmp("Z",buffer) == 0) {
        if(flag_print) printf("Gamma                                      Z = 0\n");
        _MEYER_MILLER_TCF_->gamma = 0.0;
    } else if(strcmp("H",buffer) == 0) {
        if(flag_print) printf("Gamma                                      H = 1/2\n");
        _MEYER_MILLER_TCF_->gamma = 0.5;
    } else if(strcmp("W",buffer) == 0) {
        _MEYER_MILLER_TCF_->gamma = (sqrt(_MEYER_MILLER_TCF_->nF + 1.0) - 1.0) / _MEYER_MILLER_TCF_->nF;
        if(flag_print) printf("Gamma                                      W = %lf\n", _MEYER_MILLER_TCF_->gamma);
    } else if(strcmp("T",buffer) == 0) {
        if(flag_print) printf("Gamma                                      T = 1/3\n");
        _MEYER_MILLER_TCF_->gamma = 1.0/3.0;
    } else {
        if(flag_print) printf("[ERROR] meyer_miller_tcf_parser(): Gamma not supported\n");
        if(flag_print) printf("[ERROR] meyer_miller_tcf_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    return;

}

void host_meyer_miller_tcf_deallocator(
    void* tcf
) {
    free(tcf); tcf = NULL;
    return;
}

void host_meyer_miller_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
