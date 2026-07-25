/**
 * @file host_x2_window_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the x2-window tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/x2_window_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _X2_WINDOW_TCF_ ((struct x2_window_tcf*)tcf)
#define _X2_WINDOW_SETUP_ ((struct setup_definition*)setup)

void* host_x2_window_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct x2_window_tcf))
    return tcf;
}

void host_x2_window_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {

    if(flag_print) printf("------------ %d TCF phase x2_window ------------\n", iTCF);

    _X2_WINDOW_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct x2_window_tcf);
    _X2_WINDOW_TCF_->nF = _X2_WINDOW_SETUP_->nF;
    
    // ! Note that the window TCF is not normalized. Thus, there shall be an extra double factor recording Tr[IK^{-1}].
    if(iTCF == 0)
        _X2_WINDOW_SETUP_->listTCFSize[iTCF] = _X2_WINDOW_SETUP_->nF*_X2_WINDOW_SETUP_->nF*2+1;
    else if (iTCF < 0) {
        if(flag_print) printf("[ERROR] x2_window_parser(): Invalid TCF index %d\n", iTCF);
        if(flag_print) printf("[ERROR] x2_window_parser(): Terminated with exit 1.\n");
        exit(1);
    } else
        _X2_WINDOW_SETUP_->listTCFSize[iTCF] = _X2_WINDOW_SETUP_->nF*_X2_WINDOW_SETUP_->nF*2+1+ _X2_WINDOW_SETUP_->listTCFSize[iTCF-1];

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        if(flag_print) printf("[ERROR] x2_window_parser(): Cannot open the file\n");
        if(flag_print) printf("[ERROR] x2_window_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "x2_window\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] x2_window_parser(): Cannot read the keyword 'x2_window'.\n");
        if(flag_print) printf("[ERROR] x2_window_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "RepresentationCorrelationFunction = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] x2_window_parser(): Cannot read the representation of the correlation function.\n");
        if(flag_print) printf("[ERROR] x2_window_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        _X2_WINDOW_SETUP_->representationSampling = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        _X2_WINDOW_SETUP_->representationSampling = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] x2_window_parser(): The representation of the correlation function is not recognized.\n");
        if(flag_print) printf("[ERROR] x2_window_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _X2_WINDOW_TCF_->representation = _X2_WINDOW_SETUP_->representationSampling;
    if(flag_print) printf("RepresentationCorrelationFunction            %s\n", buffer);
   
    // signalRead = fscanf(tcf_fp, "Gamma = %lf\n", &(_X2_WINDOW_TCF_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] meyer_miller_parser(): Cannot read the gamma of the correlation function.\n");
    //     if(flag_print) printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                       %lf\n", _X2_WINDOW_TCF_->gamma);

    _X2_WINDOW_TCF_->gamma = (sqrt(_X2_WINDOW_TCF_->nF + 1.0) - 1.0) / _X2_WINDOW_TCF_->nF;

    return;

}

void host_x2_window_tcf_deallocator(
    void* tcf
) {
    free(tcf); tcf = NULL;
    return;
}

void host_x2_window_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
