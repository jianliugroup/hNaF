/**
 * @file host_uniform_domination_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the uniform_domination tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/uniform_domination_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _UNIFORM_DOMINATION_TCF_ ((struct uniform_domination_tcf*)tcf)
#define _UNIFORM_DOMINATION_SETUP_ ((struct setup_definition*)setup)

void* host_uniform_domination_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct uniform_domination_tcf))
    return tcf;
}

void host_uniform_domination_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {

    if(flag_print) printf("------------ %d TCF phase uniform_domination ------------\n", iTCF);

    _UNIFORM_DOMINATION_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct uniform_domination_tcf);
    _UNIFORM_DOMINATION_TCF_->nF = _UNIFORM_DOMINATION_SETUP_->nF;

    if(iTCF == 0)
        _UNIFORM_DOMINATION_SETUP_->listTCFSize[iTCF] = _UNIFORM_DOMINATION_SETUP_->nF*_UNIFORM_DOMINATION_SETUP_->nF*2;
    else if (iTCF < 0) {
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Invalid TCF index %d\n", iTCF);
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Terminated with exit 1.\n");
        exit(1);
    } else
        _UNIFORM_DOMINATION_SETUP_->listTCFSize[iTCF] = _UNIFORM_DOMINATION_SETUP_->nF*_UNIFORM_DOMINATION_SETUP_->nF*2 + _UNIFORM_DOMINATION_SETUP_->listTCFSize[iTCF-1];

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Cannot open the file\n");
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "uniform_domination\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Cannot read the keyword 'uniform_domination'.\n");
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "RepresentationCorrelationFunction = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Cannot read the representation of the correlation function.\n");
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        _UNIFORM_DOMINATION_SETUP_->representationSampling = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        _UNIFORM_DOMINATION_SETUP_->representationSampling = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] uniform_domination_parser(): The representation of the correlation function is not recognized.\n");
        if(flag_print) printf("[ERROR] uniform_domination_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _UNIFORM_DOMINATION_TCF_->representation = _UNIFORM_DOMINATION_SETUP_->representationSampling;
    if(flag_print) printf("RepresentationCorrelationFunction            %s\n", buffer);

    
    // signalRead = fscanf(tcf_fp, "Gamma = %lf\n", &(_UNIFORM_DOMINATION_TCF_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] uniform_domination_parser(): Cannot read the gamma of the correlation function.\n");
    //     if(flag_print) printf("[ERROR] uniform_domination_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                       %lf\n", _UNIFORM_DOMINATION_TCF_->gamma);

    // // ! alpha_{RM} = (F-1)/(sum_{n=1...F} 1/n - 1) = (1+F\gamma), beta_{RM} = (1-alpha_{RM})/F = -\gamma
    // // _UNIFORM_DOMINATION_TCF_->alpha = -1.0;
    // // for(int em = 0; em < _UNIFORM_DOMINATION_TCF_->nF; em++) {
    // //     _UNIFORM_DOMINATION_TCF_->alpha += 1.0/(1.0+em);
    // // }
    // // _UNIFORM_DOMINATION_TCF_->alpha = (_UNIFORM_DOMINATION_TCF_->nF-1.0)/_UNIFORM_DOMINATION_TCF_->alpha;
    // // _UNIFORM_DOMINATION_TCF_->beta = (1.0-_UNIFORM_DOMINATION_TCF_->alpha)/_UNIFORM_DOMINATION_TCF_->nF;
    
    // _UNIFORM_DOMINATION_TCF_->alpha = 1.0 + _UNIFORM_DOMINATION_TCF_->nF*_UNIFORM_DOMINATION_TCF_->gamma;
    // _UNIFORM_DOMINATION_TCF_->beta = -_UNIFORM_DOMINATION_TCF_->gamma;
    
    // ! gamma_{TCF} = F^{-1} (F-H(F))/(H(F)-1), where H(F) is the harmonic number \sum_{n=1}^{F} 1/n
    _UNIFORM_DOMINATION_TCF_->gamma = 0.0;
    for(int em = 0; em < _UNIFORM_DOMINATION_TCF_->nF; em++) {
        _UNIFORM_DOMINATION_TCF_->gamma += 1.0/(1.0+em);
    }   // ! here gamma is the harmonic number, and the gamma in the following is the exact gamma.
    _UNIFORM_DOMINATION_TCF_->gamma = 1.0/_UNIFORM_DOMINATION_TCF_->nF * (_UNIFORM_DOMINATION_TCF_->nF - _UNIFORM_DOMINATION_TCF_->gamma) / (_UNIFORM_DOMINATION_TCF_->gamma - 1.0);
    return;

}

void host_uniform_domination_tcf_deallocator(
    void* tcf
) {
    free(tcf); tcf = NULL;
    return;
}

void host_uniform_domination_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
