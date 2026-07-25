/**
 * @file host_stiefel_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the stiefel manifold electronic initial condition functions on host
 * @version 0.1
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/eic/stiefel_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _STIEFEL_EIC_ ((struct stiefel_eic*)eic)
#define _STIEFEL_SETUP_ ((struct setup_definition*)setup)

void* host_stiefel_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_HOST_(eic,void,1,sizeof(struct stiefel_eic))
    return eic;
}

void host_stiefel_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
) {
    
    if(flag_print) printf("------------ EIC phase stiefel ------------\n");

    _STIEFEL_SETUP_->electronicInitialConditionSize = sizeof(struct stiefel_eic);
    _STIEFEL_EIC_->nF = _STIEFEL_SETUP_->nF;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(eic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] stiefel_parser(): Cannot open the file %s\n", eic_file);
        if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationInitialCondition = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] stiefel_parser(): Cannot read the electronic initial condition representation\n");
        if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          diabatic\n");
        _STIEFEL_SETUP_->representationInitialCondition = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          adiabatic\n");
        _STIEFEL_SETUP_->representationInitialCondition = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] stiefel_parser(): RepresentationInitialCondition not supported\n");
        if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _STIEFEL_EIC_->representation = _STIEFEL_SETUP_->representationInitialCondition;
    
    // signalRead = fscanf(fp, "Gamma = %lf\n", &(_STIEFEL_EIC_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] stiefel_parser(): Cannot read the stiefel gamma\n");
    //     if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                      %lf\n", _STIEFEL_EIC_->gamma);
    signalRead = fscanf(fp, "Gamma = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] spherical_parser(): Cannot read the spherical gamma\n");
        if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    if(strcmp(buffer, "H") == 0) {
        if(flag_print) printf("Gamma                                      H\n");
        _STIEFEL_EIC_->gamma = 0.5;
    } else if(strcmp(buffer, "W") == 0) {
        if(flag_print) printf("Gamma                                      W\n");
        _STIEFEL_EIC_->gamma = (sqrt(_STIEFEL_EIC_->nF + 1.0) - 1.0) / _STIEFEL_EIC_->nF;
    } else {
        if(flag_print) printf("[ERROR] spherical_parser(): Gamma value not supported\n");
        if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Gamma_value                                %lf\n", _STIEFEL_EIC_->gamma); 

    signalRead = fscanf(fp, "Density_matrix_mode = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] stiefel_parser(): Cannot read the density matrix mode\n");
        if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("single_state",buffer,12) == 0) {
        if(flag_print) printf("Density_matrix_mode                        single_state\n");
        signalRead = fscanf(fp, "Initial_state = %d\n", &(_STIEFEL_SETUP_->initialState));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] stiefel_parser(): Cannot read the initial state\n");
            if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Initial_state                              %d\n", _STIEFEL_SETUP_->initialState);
        _STIEFEL_EIC_->initialState = _STIEFEL_SETUP_->initialState;
        
        _STIEFEL_EIC_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_STIEFEL_SETUP_->nF*_STIEFEL_SETUP_->nF);
        for(int i = 0; i < _STIEFEL_SETUP_->nF; i++) {
            for(int j = 0; j < _STIEFEL_SETUP_->nF; j++) {
                _STIEFEL_EIC_->initialDensityMatrix[_STIEFEL_SETUP_->nF*i+j] = 0.0;
            }
        }
        _STIEFEL_EIC_->initialDensityMatrix[_STIEFEL_SETUP_->nF*_STIEFEL_SETUP_->initialState+_STIEFEL_SETUP_->initialState] = 1.0;

    } else if(strncmp("density_matrix",buffer,11) == 0) {
        if(flag_print) printf("Density_matrix_mode                        density_matrix\n");
        
        // ! [Exclusion] The Stiefel EIC does not support density matrix mode without initial state declared explicitly.
        
        if(flag_print) printf("[ERROR] stiefel_parser(): Density_matrix_mode not supported: The Stiefel EIC does not support density matrix mode without explicitly defined initial state.\n");
        if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
        exit(1);

        // ! [Exclusion, continuation] Yet I left the code reading a density matrix for future development.
        // TODO. Successors may implement a randomly-determined intiial state or projection-determined initial state or a QR/LU (I forgot which is the case) decomposed Stiefel/cv initialization.

        fscanf(fp,"Density_matrix\n");
        _STIEFEL_SETUP_->initialState = -1;   // initialize postponed.
        _STIEFEL_EIC_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_STIEFEL_SETUP_->nF*_STIEFEL_SETUP_->nF);
        double re, im;
        for(int i = 0; i < _STIEFEL_SETUP_->nF; i++) {
            for(int j = 0; j < _STIEFEL_SETUP_->nF; j++) {
                signalRead = fscanf(fp, "%lf %lf ", &re, &im);
                if(signalRead != 2) {
                    if(flag_print) printf("[ERROR] stiefel_parser(): Cannot read the initial density matrix\n");
                    if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
                    exit(1);
                }
                _STIEFEL_EIC_->initialDensityMatrix[_STIEFEL_SETUP_->nF*i+j] = re + I*im;
            }
            fscanf(fp,"\n");
        }
        if(flag_print) printf("Density_matrix\n");
        for(int i = 0; i < _STIEFEL_SETUP_->nF; i++) {
            for(int j = 0; j < _STIEFEL_SETUP_->nF; j++) {
                if(flag_print) printf("%lf %lf ", creal(_STIEFEL_EIC_->initialDensityMatrix[_STIEFEL_SETUP_->nF*i+j]), cimag(_STIEFEL_EIC_->initialDensityMatrix[_STIEFEL_SETUP_->nF*i+j]));
            }
            if(flag_print) printf("\n");
        }

    } else {
        if(flag_print) printf("[ERROR] stiefel_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] stiefel_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    fclose(fp);
    return;
}

void host_stiefel_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_STIEFEL_EIC_->initialDensityMatrix);
    free(_STIEFEL_EIC_); eic = NULL;
    return;
}

void host_stiefel_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    // Nothing is done.
    return;
}
