/**
 * @file host_triangle_window_offonly_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the off-diangonal only triangle-window tcf
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/triangle_window_offonly_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _MARK_DCMPLX_DEFINED
#define _MARK_DCMPLX_DEFINED
typedef double complex dcmplx;
#endif // _MARK_DCMPLX_DEFINED

#define _TRIANGLE_WINDOW_OFFONLY_TCF_ ((struct triangle_window_offonly_tcf*)tcf)
#define _TRIANGLE_WINDOW_OFFONLY_SETUP_ ((struct setup_definition*)setup)

void* host_triangle_window_offonly_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct triangle_window_offonly_tcf))
    return tcf;
}

void host_triangle_window_offonly_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flagPrint
) {

    if(flagPrint) printf("------------ %d TCF phase triangle_window_offonly ------------\n", iTCF);

    _TRIANGLE_WINDOW_OFFONLY_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct triangle_window_offonly_tcf);
    _TRIANGLE_WINDOW_OFFONLY_TCF_->nF = _TRIANGLE_WINDOW_OFFONLY_SETUP_->nF;
    
    // ! Note that the window TCF is not normalized. Thus, there shall be an extra double factor recording Tr[IK^{-1}].
    if(iTCF == 0)
        _TRIANGLE_WINDOW_OFFONLY_SETUP_->listTCFSize[iTCF] = _TRIANGLE_WINDOW_OFFONLY_SETUP_->nF*_TRIANGLE_WINDOW_OFFONLY_SETUP_->nF*2+1;
    else if (iTCF < 0) {
        printf("[ERROR] triangle_window_offonly_parser(): Invalid TCF index %d\n", iTCF);
        printf("[ERROR] triangle_window_offonly_parser(): Terminated with exit 1.\n");
        exit(1);
    } else
        _TRIANGLE_WINDOW_OFFONLY_SETUP_->listTCFSize[iTCF] = _TRIANGLE_WINDOW_OFFONLY_SETUP_->nF*_TRIANGLE_WINDOW_OFFONLY_SETUP_->nF*2+1+ _TRIANGLE_WINDOW_OFFONLY_SETUP_->listTCFSize[iTCF-1];

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        printf("[ERROR] triangle_window_offonly_parser(): Cannot open the file\n");
        printf("[ERROR] triangle_window_offonly_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "triangle_window_offonly\n");
    if(signalRead != 0) {
        printf("[ERROR] triangle_window_offonly_parser(): Cannot read the keyword 'triangle_window_offonly'.\n");
        printf("[ERROR] triangle_window_offonly_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "RepresentationCorrelationFunction = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] triangle_window_offonly_parser(): Cannot read the representation of the correlation function.\n");
        printf("[ERROR] triangle_window_offonly_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        _TRIANGLE_WINDOW_OFFONLY_SETUP_->representationSampling = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        _TRIANGLE_WINDOW_OFFONLY_SETUP_->representationSampling = _REPRESENTATION_ADIABATIC;
    } else {
        printf("[ERROR] triangle_window_offonly_parser(): The representation of the correlation function is not recognized.\n");
        printf("[ERROR] triangle_window_offonly_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _TRIANGLE_WINDOW_OFFONLY_TCF_->representation = _TRIANGLE_WINDOW_OFFONLY_SETUP_->representationSampling;
    if(flagPrint) printf("RepresentationCorrelationFunction            %s\n", buffer);
   
    signalRead = fscanf(tcf_fp, "Gamma = %lf\n", &(_TRIANGLE_WINDOW_OFFONLY_TCF_->gamma));
    if(signalRead != 1) {
        printf("[ERROR] meyer_miller_parser(): Cannot read the gamma of the correlation function.\n");
        printf("[ERROR] meyer_miller_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flagPrint) printf("Gamma                                       %lf\n", _TRIANGLE_WINDOW_OFFONLY_TCF_->gamma);

    _SAFE_MALLOC_HOST_(_TRIANGLE_WINDOW_OFFONLY_TCF_->initialDensityMatrix,dcmplx,_TRIANGLE_WINDOW_OFFONLY_TCF_->nF*_TRIANGLE_WINDOW_OFFONLY_TCF_->nF,sizeof(dcmplx));

    signalRead = fscanf(tcf_fp, "Density_matrix_mode = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] spherical_parser(): Cannot read the density matrix mode\n");
        printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("single_state",buffer,12) == 0) {
        int initialState;
        if(flagPrint) printf("Density_matrix_mode                        single_state\n");
        signalRead = fscanf(tcf_fp, "Initial_state = %d\n", &initialState);
        if(signalRead != 1) {
            printf("[ERROR] spherical_parser(): Cannot read the initial state\n");
            printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flagPrint) printf("Initial_state                              %d\n", initialState);

        for(int i = 0; i < _TRIANGLE_WINDOW_OFFONLY_TCF_->nF; i++) {
            for(int j = 0; j < _TRIANGLE_WINDOW_OFFONLY_TCF_->nF; j++) {
                _TRIANGLE_WINDOW_OFFONLY_TCF_->initialDensityMatrix[_TRIANGLE_WINDOW_OFFONLY_TCF_->nF*i+j] = 0.0;
            }
        }
        _TRIANGLE_WINDOW_OFFONLY_TCF_->initialDensityMatrix[_TRIANGLE_WINDOW_OFFONLY_TCF_->nF*initialState+initialState] = 1.0;

    } else if(strncmp("density_matrix",buffer,11) == 0) {
        if(flagPrint) printf("Density_matrix_mode                        density_matrix\n");
        fscanf(tcf_fp,"Density_matrix\n");

        double re, im;
        for(int i = 0; i < _TRIANGLE_WINDOW_OFFONLY_TCF_->nF; i++) {
            for(int j = 0; j < _TRIANGLE_WINDOW_OFFONLY_TCF_->nF; j++) {
                signalRead = fscanf(tcf_fp, "%lf %lf ", &re, &im);
                if(signalRead != 2) {
                    printf("[ERROR] spherical_parser(): Cannot read the initial density matrix\n");
                    printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
                    exit(1);
                }
                _TRIANGLE_WINDOW_OFFONLY_TCF_->initialDensityMatrix[_TRIANGLE_WINDOW_OFFONLY_TCF_->nF*i+j] = re + I*im;
            }
            fscanf(tcf_fp,"\n");
        }
        if(flagPrint) printf("Density_matrix\n");
        for(int i = 0; i < _TRIANGLE_WINDOW_OFFONLY_TCF_->nF; i++) {
            for(int j = 0; j < _TRIANGLE_WINDOW_OFFONLY_TCF_->nF; j++) {
                if(flagPrint) printf("%lf %lf ", creal(_TRIANGLE_WINDOW_OFFONLY_TCF_->initialDensityMatrix[_TRIANGLE_WINDOW_OFFONLY_TCF_->nF*i+j]), cimag(_TRIANGLE_WINDOW_OFFONLY_TCF_->initialDensityMatrix[_TRIANGLE_WINDOW_OFFONLY_TCF_->nF*i+j]));
            }
            if(flagPrint) printf("\n");
        }
    } else {
        printf("[ERROR] spherical_parser(): Density_matrix_mode not supported\n");
        printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    return;

}

void host_triangle_window_offonly_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_TRIANGLE_WINDOW_OFFONLY_TCF_->initialDensityMatrix);
    free(tcf); tcf = NULL;
    return;
}

void host_triangle_window_offonly_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
