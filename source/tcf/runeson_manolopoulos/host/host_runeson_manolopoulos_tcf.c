/**
 * @file host_runeson_manolopoulos_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the runeson-manolopoulos tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/runeson_manolopoulos_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _RUNESON_MANOLOPOULOS_TCF_ ((struct runeson_manolopoulos_tcf*)tcf)
#define _RUNESON_MANOLOPOULOS_SETUP_ ((struct setup_definition*)setup)

void* host_runeson_manolopoulos_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct runeson_manolopoulos_tcf))
    return tcf;
}

void host_runeson_manolopoulos_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {

    if(flag_print) printf("------------ %d TCF phase runeson_manolopoulos ------------\n", iTCF);

    _RUNESON_MANOLOPOULOS_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct runeson_manolopoulos_tcf);
    _RUNESON_MANOLOPOULOS_TCF_->nF = _RUNESON_MANOLOPOULOS_SETUP_->nF;

    if(iTCF == 0)
        _RUNESON_MANOLOPOULOS_SETUP_->listTCFSize[iTCF] = _RUNESON_MANOLOPOULOS_SETUP_->nF*_RUNESON_MANOLOPOULOS_SETUP_->nF*2;
    else if (iTCF < 0) {
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Invalid TCF index %d\n", iTCF);
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Terminated with exit 1.\n");
        exit(1);
    } else
        _RUNESON_MANOLOPOULOS_SETUP_->listTCFSize[iTCF] = _RUNESON_MANOLOPOULOS_SETUP_->nF*_RUNESON_MANOLOPOULOS_SETUP_->nF*2 + _RUNESON_MANOLOPOULOS_SETUP_->listTCFSize[iTCF-1];

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Cannot open the file\n");
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "runeson_manolopoulos\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Cannot read the keyword 'runeson_manolopoulos'.\n");
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "RepresentationCorrelationFunction = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Cannot read the representation of the correlation function.\n");
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        _RUNESON_MANOLOPOULOS_SETUP_->representationSampling = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        _RUNESON_MANOLOPOULOS_SETUP_->representationSampling = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): The representation of the correlation function is not recognized.\n");
        if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _RUNESON_MANOLOPOULOS_TCF_->representation = _RUNESON_MANOLOPOULOS_SETUP_->representationSampling;
    if(flag_print) printf("RepresentationCorrelationFunction            %s\n", buffer);

    
    // signalRead = fscanf(tcf_fp, "Gamma = %lf\n", &(_RUNESON_MANOLOPOULOS_TCF_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Cannot read the gamma of the correlation function.\n");
    //     if(flag_print) printf("[ERROR] runeson_manolopoulos_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                       %lf\n", _RUNESON_MANOLOPOULOS_TCF_->gamma);

    // // ! alpha_{RM} = (F-1)/(sum_{n=1...F} 1/n - 1) = (1+F\gamma), beta_{RM} = (1-alpha_{RM})/F = -\gamma
    // // _RUNESON_MANOLOPOULOS_TCF_->alpha = -1.0;
    // // for(int em = 0; em < _RUNESON_MANOLOPOULOS_TCF_->nF; em++) {
    // //     _RUNESON_MANOLOPOULOS_TCF_->alpha += 1.0/(1.0+em);
    // // }
    // // _RUNESON_MANOLOPOULOS_TCF_->alpha = (_RUNESON_MANOLOPOULOS_TCF_->nF-1.0)/_RUNESON_MANOLOPOULOS_TCF_->alpha;
    // // _RUNESON_MANOLOPOULOS_TCF_->beta = (1.0-_RUNESON_MANOLOPOULOS_TCF_->alpha)/_RUNESON_MANOLOPOULOS_TCF_->nF;
    
    // _RUNESON_MANOLOPOULOS_TCF_->alpha = 1.0 + _RUNESON_MANOLOPOULOS_TCF_->nF*_RUNESON_MANOLOPOULOS_TCF_->gamma;
    // _RUNESON_MANOLOPOULOS_TCF_->beta = -_RUNESON_MANOLOPOULOS_TCF_->gamma;
    
    // ! gamma_{TCF} = F^{-1} (F-H(F))/(H(F)-1), where H(F) is the harmonic number \sum_{n=1}^{F} 1/n
    _RUNESON_MANOLOPOULOS_TCF_->gamma = 0.0;
    for(int em = 0; em < _RUNESON_MANOLOPOULOS_TCF_->nF; em++) {
        _RUNESON_MANOLOPOULOS_TCF_->gamma += 1.0/(1.0+em);
    }   // ! here gamma is the harmonic number, and the gamma in the following is the exact gamma.
    _RUNESON_MANOLOPOULOS_TCF_->gamma = 1.0/_RUNESON_MANOLOPOULOS_TCF_->nF * (_RUNESON_MANOLOPOULOS_TCF_->nF - _RUNESON_MANOLOPOULOS_TCF_->gamma) / (_RUNESON_MANOLOPOULOS_TCF_->gamma - 1.0);
    return;

}

void host_runeson_manolopoulos_tcf_deallocator(
    void* tcf
) {
    free(tcf); tcf = NULL;
    return;
}

void host_runeson_manolopoulos_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
