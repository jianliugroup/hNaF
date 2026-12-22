/**
 * @file host_mean_field_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the mean field dynamics function on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/dynamics/mean_field_dynamics.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MEAN_FIELD_DYNAMICS_ ((struct mean_field_dynamics*)dynamics)
#define _MEAN_FIELD_SETUP_ ((struct setup_definition*)setup)

void* host_mean_field_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_HOST_(dynamics,void,1,sizeof(struct mean_field_dynamics));
    return dynamics;
}

void host_mean_field_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
) {
    
    _MEAN_FIELD_SETUP_->switchASDiagonalSampler = 0;
    _MEAN_FIELD_SETUP_->switchCSDMInitializer = 0;
    _MEAN_FIELD_SETUP_->switchNAFSHInitializer = 0;

    if(flag_print) printf("------------ Dynamics phase mean-field ------------\n");

    _MEAN_FIELD_SETUP_->dynamicsSize = sizeof(struct mean_field_dynamics);
    _MEAN_FIELD_DYNAMICS_->nF = _MEAN_FIELD_SETUP_->nF;
    _MEAN_FIELD_DYNAMICS_->nN = _MEAN_FIELD_SETUP_->nN;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(dynamics_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Cannot open the file %s\n", dynamics_file);
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Cannot read the dynamics representation\n");
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        if(flag_print) printf("RepresentationDynamics                      diabatic\n");
        _MEAN_FIELD_DYNAMICS_->representation = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationDynamics                      adiabatic\n");
        _MEAN_FIELD_DYNAMICS_->representation = _REPRESENTATION_ADIABATIC;
    } else if(strncmp("nonadc-diabatic",buffer,15) == 0) {
        if(flag_print) printf("RepresentationDynamics                      nonadc-diabatic\n");
        _MEAN_FIELD_DYNAMICS_->representation = _REPRESENTATION_NONADC_DIABATIC;
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): nonadc-diabatic representation is not supported in mean-field dynamics. Terminated with exit 1.\n");
        exit(1);
    } else {
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): RepresentationDynamics not supported\n");
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MEAN_FIELD_SETUP_->representationDynamics = _MEAN_FIELD_DYNAMICS_->representation;
    
    signalRead = fscanf(fp, "RepresentationElectronicDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Cannot read the electronic dynamics representation\n");
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            diabatic\n");
        _MEAN_FIELD_DYNAMICS_->electronicRepresentation = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            adiabatic\n");
        _MEAN_FIELD_DYNAMICS_->electronicRepresentation = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): RepresentationElectronicDynamics not supported\n");
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MEAN_FIELD_SETUP_->representationDynamicsElectronic = _MEAN_FIELD_DYNAMICS_->electronicRepresentation;

    // signalRead = fscanf(fp, "Gamma = %lf\n", &(_MEAN_FIELD_DYNAMICS_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Cannot read the mean-field gamma\n");
    //     if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                      %lf\n", _MEAN_FIELD_DYNAMICS_->gamma);

    signalRead = fscanf(fp, "Gamma = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Cannot read the mean-field gamma\n");
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strcmp("Z",buffer) == 0) {
        if(flag_print) printf("Gamma                                      Z = 0\n");
        _MEAN_FIELD_DYNAMICS_->gamma = 0.0;
    } else if(strcmp("H",buffer) == 0) {
        if(flag_print) printf("Gamma                                      H = 1/2\n");
        _MEAN_FIELD_DYNAMICS_->gamma = 0.5;
    } else if(strcmp("W",buffer) == 0) {
        _MEAN_FIELD_DYNAMICS_->gamma = (sqrt(_MEAN_FIELD_DYNAMICS_->nF + 1.0) - 1.0) / _MEAN_FIELD_DYNAMICS_->nF;
        if(flag_print) printf("Gamma                                      W = %lf\n", _MEAN_FIELD_DYNAMICS_->gamma);
    } else if(strcmp("T",buffer) == 0) {
        if(flag_print) printf("Gamma                                      T = 1/3\n");
        _MEAN_FIELD_DYNAMICS_->gamma = 1.0/3.0;
    } else {
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Gamma not supported\n");
        if(flag_print) printf("[ERROR] mean_field_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    fclose(fp);
    return;
}

void host_mean_field_dynamics_deallocator(
    void* dynamics
) {
    free(dynamics); dynamics = NULL;
    return;
}

void host_mean_field_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    // Nothing is done.
    return;
}
