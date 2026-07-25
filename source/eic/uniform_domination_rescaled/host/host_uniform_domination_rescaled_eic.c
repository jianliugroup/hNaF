/**
 * @file host_uniform_domination_rescaled_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the uniform_domination_rescaled electronic initial condition functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/eic/uniform_domination_rescaled_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _UNIFORM_DOMINATION_RESCALED_EIC_ ((struct uniform_domination_rescaled_eic*)eic)
#define _UNIFORM_DOMINATION_RESCALED_SETUP_ ((struct setup_definition*)setup)

void* host_uniform_domination_rescaled_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_HOST_(eic,void,1,sizeof(struct uniform_domination_rescaled_eic))
    return eic;
}

void host_uniform_domination_rescaled_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
) {
    
    if(flag_print) printf("------------ EIC phase uniform_domination_rescaled ------------\n");

    _UNIFORM_DOMINATION_RESCALED_SETUP_->electronicInitialConditionSize = sizeof(struct uniform_domination_rescaled_eic);
    _UNIFORM_DOMINATION_RESCALED_EIC_->nF = _UNIFORM_DOMINATION_RESCALED_SETUP_->nF;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(eic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Cannot open the file %s\n", eic_file);
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationInitialCondition = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Cannot read the electronic initial condition representation\n");
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          diabatic\n");
        _UNIFORM_DOMINATION_RESCALED_SETUP_->representationInitialCondition = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          adiabatic\n");
        _UNIFORM_DOMINATION_RESCALED_SETUP_->representationInitialCondition = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): RepresentationInitialCondition not supported\n");
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _UNIFORM_DOMINATION_RESCALED_EIC_->representation = _UNIFORM_DOMINATION_RESCALED_SETUP_->representationInitialCondition;

    // signalRead = fscanf(fp, "Gamma = %lf\n", &(_UNIFORM_DOMINATION_RESCALED_EIC_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Cannot read the uniform_domination_resclaed gamma\n");
    //     if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                      %lf\n", _UNIFORM_DOMINATION_RESCALED_EIC_->gamma);

    signalRead = fscanf(fp, "Gamma = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] spherical_parser(): Cannot read the spherical gamma\n");
        if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    if(strcmp(buffer, "W") == 0) {
        if(flag_print) printf("Gamma                                      W\n");
        _UNIFORM_DOMINATION_RESCALED_EIC_->gamma = (sqrt(_UNIFORM_DOMINATION_RESCALED_EIC_->nF + 1.0) - 1.0) / _UNIFORM_DOMINATION_RESCALED_EIC_->nF;
    } else {
        if(flag_print) printf("[ERROR] spherical_parser(): Gamma value not supported\n");
        if(flag_print) printf("[ERROR] spherical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Gamma_value                                %lf\n", _UNIFORM_DOMINATION_RESCALED_EIC_->gamma); 

    signalRead = fscanf(fp, "Density_matrix_mode = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Cannot read the density matrix mode\n");
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("single_state",buffer,12) == 0) {
        if(flag_print) printf("Density_matrix_mode                        single_state\n");
        signalRead = fscanf(fp, "Initial_state = %d\n", &(_UNIFORM_DOMINATION_RESCALED_SETUP_->initialState));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Cannot read the initial state\n");
            if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        _UNIFORM_DOMINATION_RESCALED_EIC_->initialState = _UNIFORM_DOMINATION_RESCALED_SETUP_->initialState;
        if(flag_print) printf("Initial_state                              %d\n", _UNIFORM_DOMINATION_RESCALED_SETUP_->initialState);
        
        _UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_UNIFORM_DOMINATION_RESCALED_SETUP_->nF*_UNIFORM_DOMINATION_RESCALED_SETUP_->nF);
        for(int i = 0; i < _UNIFORM_DOMINATION_RESCALED_SETUP_->nF; i++) {
            for(int j = 0; j < _UNIFORM_DOMINATION_RESCALED_SETUP_->nF; j++) {
                _UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix[_UNIFORM_DOMINATION_RESCALED_SETUP_->nF*i+j] = 0.0;
            }
        }
        _UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix[_UNIFORM_DOMINATION_RESCALED_SETUP_->nF*_UNIFORM_DOMINATION_RESCALED_SETUP_->initialState+_UNIFORM_DOMINATION_RESCALED_SETUP_->initialState] = 1.0;

    } else if(strncmp("density_matrix",buffer,11) == 0) {
        if(flag_print) printf("Density_matrix_mode                        density_matrix\n");
        fscanf(fp,"Density_matrix\n");
        _UNIFORM_DOMINATION_RESCALED_SETUP_->initialState = -1;   // initialize postponed.
        _UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_UNIFORM_DOMINATION_RESCALED_SETUP_->nF*_UNIFORM_DOMINATION_RESCALED_SETUP_->nF);
        double re, im;
        for(int i = 0; i < _UNIFORM_DOMINATION_RESCALED_SETUP_->nF; i++) {
            for(int j = 0; j < _UNIFORM_DOMINATION_RESCALED_SETUP_->nF; j++) {
                signalRead = fscanf(fp, "%lf %lf ", &re, &im);
                if(signalRead != 2) {
                    if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Cannot read the initial density matrix\n");
                    if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
                    exit(1);
                }
                _UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix[_UNIFORM_DOMINATION_RESCALED_SETUP_->nF*i+j] = re + I*im;
            }
            fscanf(fp,"\n");
        }
        if(flag_print) printf("Density_matrix\n");
        for(int i = 0; i < _UNIFORM_DOMINATION_RESCALED_SETUP_->nF; i++) {
            for(int j = 0; j < _UNIFORM_DOMINATION_RESCALED_SETUP_->nF; j++) {
                if(flag_print) printf("%lf %lf ", creal(_UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix[_UNIFORM_DOMINATION_RESCALED_SETUP_->nF*i+j]), cimag(_UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix[_UNIFORM_DOMINATION_RESCALED_SETUP_->nF*i+j]));
            }
            if(flag_print) printf("\n");
        }

        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] uniform_domination_rescaled_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    fclose(fp);
    return;
}

void host_uniform_domination_rescaled_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_UNIFORM_DOMINATION_RESCALED_EIC_->initialDensityMatrix);
    free(_UNIFORM_DOMINATION_RESCALED_EIC_); eic = NULL;
    return;
}

void host_uniform_domination_rescaled_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    // Nothing is done.
    return;
}
