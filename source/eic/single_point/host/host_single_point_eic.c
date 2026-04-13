/**
 * @file host_single_point_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the single_point electronic initial condition functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/eic/single_point_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _SINGLE_POINT_EIC_ ((struct single_point_eic*)eic)
#define _SINGLE_POINT_SETUP_ ((struct setup_definition*)setup)

void* host_single_point_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_HOST_(eic,void,1,sizeof(struct single_point_eic))
    return eic;
}

void host_single_point_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
) {
    
    if(flag_print) printf("------------ EIC phase single_point ------------\n");

    _SINGLE_POINT_SETUP_->electronicInitialConditionSize = sizeof(struct single_point_eic);
    _SINGLE_POINT_EIC_->nF = _SINGLE_POINT_SETUP_->nF;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(eic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] single_point_parser(): Cannot open the file %s\n", eic_file);
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationInitialCondition = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the electronic initial condition representation\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          diabatic\n");
        _SINGLE_POINT_SETUP_->representationInitialCondition = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          adiabatic\n");
        _SINGLE_POINT_SETUP_->representationInitialCondition = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] single_point_parser(): RepresentationInitialCondition not supported\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _SINGLE_POINT_EIC_->representation = _SINGLE_POINT_SETUP_->representationInitialCondition;
    
    signalRead = fscanf(fp, "Density_matrix_mode = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the density matrix mode\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("single_state",buffer,12) == 0) {
        if(flag_print) printf("Density_matrix_mode                        single_state\n");
        signalRead = fscanf(fp, "Initial_state = %d\n", &(_SINGLE_POINT_SETUP_->initialState));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the initial state\n");
            if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Initial_state                              %d\n", _SINGLE_POINT_SETUP_->initialState);
        _SINGLE_POINT_EIC_->initialState = _SINGLE_POINT_SETUP_->initialState;
        
        _SINGLE_POINT_EIC_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_SINGLE_POINT_SETUP_->nF*_SINGLE_POINT_SETUP_->nF);
        for(int i = 0; i < _SINGLE_POINT_SETUP_->nF; i++) {
            for(int j = 0; j < _SINGLE_POINT_SETUP_->nF; j++) {
                _SINGLE_POINT_EIC_->initialDensityMatrix[_SINGLE_POINT_SETUP_->nF*i+j] = 0.0;
            }
        }
        _SINGLE_POINT_EIC_->initialDensityMatrix[_SINGLE_POINT_SETUP_->nF*_SINGLE_POINT_SETUP_->initialState+_SINGLE_POINT_SETUP_->initialState] = 1.0;

    } else if(strncmp("density_matrix",buffer,11) == 0) {
        // if(flag_print) printf("Density_matrix_mode                        density_matrix\n");
        // fscanf(fp,"Density_matrix\n");
        // _SINGLE_POINT_SETUP_->initialState = -1;   // initialize postponed.
        // _SINGLE_POINT_EIC_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_SINGLE_POINT_SETUP_->nF*_SINGLE_POINT_SETUP_->nF);
        // double re, im;
        // for(int i = 0; i < _SINGLE_POINT_SETUP_->nF; i++) {
        //     for(int j = 0; j < _SINGLE_POINT_SETUP_->nF; j++) {
        //         signalRead = fscanf(fp, "%lf %lf ", &re, &im);
        //         if(signalRead != 2) {
        //             if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the initial density matrix\n");
        //             if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        //             exit(1);
        //         }
        //         _SINGLE_POINT_EIC_->initialDensityMatrix[_SINGLE_POINT_SETUP_->nF*i+j] = re + I*im;
        //     }
        //     fscanf(fp,"\n");
        // }
        // if(flag_print) printf("Density_matrix\n");
        // for(int i = 0; i < _SINGLE_POINT_SETUP_->nF; i++) {
        //     for(int j = 0; j < _SINGLE_POINT_SETUP_->nF; j++) {
        //         if(flag_print) printf("%lf %lf ", creal(_SINGLE_POINT_EIC_->initialDensityMatrix[_SINGLE_POINT_SETUP_->nF*i+j]), cimag(_SINGLE_POINT_EIC_->initialDensityMatrix[_SINGLE_POINT_SETUP_->nF*i+j]));
        //     }
        //     if(flag_print) printf("\n");
        // }
        if(flag_print) printf("[ERROR] single_point_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        if(flag_print) printf("[ERROR] single_point_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    fclose(fp);
    return;
}

void host_single_point_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_SINGLE_POINT_EIC_->initialDensityMatrix);
    free(_SINGLE_POINT_EIC_); eic = NULL;
    return;
}

void host_single_point_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    // Nothing is done.
    return;
}
