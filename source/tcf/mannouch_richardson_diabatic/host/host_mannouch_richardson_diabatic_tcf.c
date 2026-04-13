/**
 * @file host_mannouch_richardson_diabatic_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the diabatic mannouch-richardson tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/mannouch_richardson_diabatic_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MANNOUCH_RICHARDSON_DIABATIC_TCF_ ((struct mannouch_richardson_diabatic_tcf*)tcf)
#define _MANNOUCH_RICHARDSON_DIABATIC_SETUP_ ((struct setup_definition*)setup)

void* host_mannouch_richardson_diabatic_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct mannouch_richardson_diabatic_tcf))
    return tcf;
}

void host_mannouch_richardson_diabatic_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {

    if(flag_print) printf("------------ %d TCF phase mannouch-richardson ------------\n", iTCF);

    _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct mannouch_richardson_diabatic_tcf);
    _MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF = _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->nF;
    if(_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF != 2) {
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): The number of electronic degrees of freedom is not 2.\n");
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): The Mannouch-Richardson time correlation function is only defined on 2 electronic degrees of freedom.\n");
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(iTCF == 0)
        _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->listTCFSize[iTCF] = _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->nF*_MANNOUCH_RICHARDSON_DIABATIC_SETUP_->nF*2;
    else if (iTCF < 0) {
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Invalid TCF index %d\n", iTCF);
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Terminated with exit 1.\n");
        exit(1);
    } else
        _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->listTCFSize[iTCF] = _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->nF*_MANNOUCH_RICHARDSON_DIABATIC_SETUP_->nF*2 + _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->listTCFSize[iTCF-1];

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Cannot open the file\n");
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "mannouch_richardson_diabatic\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Cannot read the keyword 'mannouch_richardson_diabatic'.\n");
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "RepresentationCorrelationFunction = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Cannot read the representation of the correlation function.\n");
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->representationSampling = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->representationSampling = _REPRESENTATION_ADIABATIC;
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): The representation of the correlation function must be diabatic.\n");
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): The representation of the correlation function is not recognized.\n");
        if(flag_print) printf("[ERROR] mannouch_richardson_diabatic_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MANNOUCH_RICHARDSON_DIABATIC_TCF_->representation = _MANNOUCH_RICHARDSON_DIABATIC_SETUP_->representationSampling;
    if(flag_print) printf("RepresentationCorrelationFunction            %s\n", buffer);

    _SAFE_MALLOC_HOST_(_MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix,dcmplx,_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF,sizeof(dcmplx));
    
    signalRead = fscanf(tcf_fp, "Density_matrix_mode = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] spherical_parser(): Cannot read the density matrix mode\n");
        if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("single_state",buffer,12) == 0) {
        int initialState;
        if(flag_print) printf("Density_matrix_mode                        single_state\n");
        signalRead = fscanf(tcf_fp, "Initial_state = %d\n", &initialState);
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] spherical_parser(): Cannot read the initial state\n");
            if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Initial_state                              %d\n", initialState);
        
        _MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF);
        for(int i = 0; i < _MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF; i++) {
            for(int j = 0; j < _MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF; j++) {
                _MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix[_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*i+j] = 0.0;
            }
        }
        _MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix[_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*initialState+initialState] = 1.0;

    } else if(strncmp("density_matrix",buffer,11) == 0) {
        if(flag_print) printf("Density_matrix_mode                        density_matrix\n");
        fscanf(tcf_fp,"Density_matrix\n");
        _MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF);
        double re, im;
        for(int i = 0; i < _MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF; i++) {
            for(int j = 0; j < _MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF; j++) {
                signalRead = fscanf(tcf_fp, "%lf %lf ", &re, &im);
                if(signalRead != 2) {
                    if(flag_print) printf("[ERROR] spherical_parser(): Cannot read the initial density matrix\n");
                    if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
                    exit(1);
                }
                _MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix[_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*i+j] = re + I*im;
            }
            fscanf(tcf_fp,"\n");
        }
        if(flag_print) printf("Density_matrix\n");
        for(int i = 0; i < _MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF; i++) {
            for(int j = 0; j < _MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF; j++) {
                if(flag_print) printf("%lf %lf ", creal(_MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix[_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*i+j]), cimag(_MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix[_MANNOUCH_RICHARDSON_DIABATIC_TCF_->nF*i+j]));
            }
            if(flag_print) printf("\n");
        }
    } else {
        if(flag_print) printf("[ERROR] spherical_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    return;

}

void host_mannouch_richardson_diabatic_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_MANNOUCH_RICHARDSON_DIABATIC_TCF_->initialDensityMatrix);
    free(tcf); tcf = NULL;
    return;
}

void host_mannouch_richardson_diabatic_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
