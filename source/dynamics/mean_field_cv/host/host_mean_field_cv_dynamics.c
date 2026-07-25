/**
 * @file host_mean_field_cv_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the mean field cv dynamics function on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/dynamics/mean_field_cv_dynamics.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MEAN_FIELD_CV_DYNAMICS_ ((struct mean_field_cv_dynamics*)dynamics)
#define _MEAN_FIELD_CV_SETUP_ ((struct setup_definition*)setup)

void* host_mean_field_cv_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_HOST_(dynamics,void,1,sizeof(struct mean_field_cv_dynamics));
    return dynamics;
}

void host_mean_field_cv_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
) {
    
    _MEAN_FIELD_CV_SETUP_->switchASDiagonalSampler = 0;
    _MEAN_FIELD_CV_SETUP_->switchCSDMInitializer = 0;
    _MEAN_FIELD_CV_SETUP_->switchNAFSHInitializer = 0;

    if(flag_print) printf("------------ Dynamics phase mean-field-cv ------------\n");

    _MEAN_FIELD_CV_SETUP_->dynamicsSize = sizeof(struct mean_field_cv_dynamics);
    _MEAN_FIELD_CV_DYNAMICS_->nF = _MEAN_FIELD_CV_SETUP_->nF;
    _MEAN_FIELD_CV_DYNAMICS_->nN = _MEAN_FIELD_CV_SETUP_->nN;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(dynamics_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Cannot open the file %s\n", dynamics_file);
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Cannot read the dynamics representation\n");
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationDynamics                      diabatic\n");
        _MEAN_FIELD_CV_DYNAMICS_->representation = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,10) == 0) {
        if(flag_print) printf("RepresentationDynamics                      adiabatic\n");
        _MEAN_FIELD_CV_DYNAMICS_->representation = _REPRESENTATION_ADIABATIC;
    } else if(strncmp("nonadc-diabatic",buffer,15) == 0) {
        if(flag_print) printf("RepresentationDynamics                      nonadc-diabatic\n");
        _MEAN_FIELD_CV_DYNAMICS_->representation = _REPRESENTATION_NONADC_DIABATIC;
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): nonadc-diabatic representation not supported in mean-field-cv dynamics\n");
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): RepresentationDynamics not supported\n");
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MEAN_FIELD_CV_SETUP_->representationDynamics = _MEAN_FIELD_CV_DYNAMICS_->representation;
    
    signalRead = fscanf(fp, "RepresentationElectronicDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Cannot read the electronic dynamics representation\n");
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            diabatic\n");
        _MEAN_FIELD_CV_DYNAMICS_->electronicRepresentation = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,10) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            adiabatic\n");
        _MEAN_FIELD_CV_DYNAMICS_->electronicRepresentation = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): RepresentationElectronicDynamics not supported\n");
        if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic = _MEAN_FIELD_CV_DYNAMICS_->electronicRepresentation;

    // signalRead = fscanf(fp, "Gamma = %lf\n", &(_MEAN_FIELD_CV_DYNAMICS_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Cannot read the mean-field gamma\n");
    //     if(flag_print) printf("[ERROR] mean_field_cv_dynamics_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                      %lf\n", _MEAN_FIELD_CV_DYNAMICS_->gamma);

    fclose(fp);
    return;
}

void host_mean_field_cv_dynamics_deallocator(
    void* dynamics
) {
    free(dynamics); dynamics = NULL;
    return;
}

void host_mean_field_cv_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    // Nothing is done.
    return;
}
