/**
 * @file host_naftw_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the NaF-TW dynamics function on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/dynamics/naftw_dynamics.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _NAFTW_DYNAMICS_ ((struct naftw_dynamics*)dynamics)
#define _NAFTW_SETUP_ ((struct setup_definition*)setup)

void* host_naftw_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_HOST_(dynamics,void,1,sizeof(struct naftw_dynamics));
    return dynamics;
}

void host_naftw_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
) {
    
    _NAFTW_SETUP_->switchASDiagonalSampler = 0;
    _NAFTW_SETUP_->switchCSDMInitializer = 0;
    _NAFTW_SETUP_->switchNAFSHInitializer = 0;

    if(flag_print) printf("------------ Dynamics phase naftw ------------\n");

    _NAFTW_SETUP_->dynamicsSize = sizeof(struct naftw_dynamics);
    _NAFTW_DYNAMICS_->nF = _NAFTW_SETUP_->nF;
    _NAFTW_DYNAMICS_->nN = _NAFTW_SETUP_->nN;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(dynamics_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Cannot open the file %s\n", dynamics_file);
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Cannot read the dynamics representation\n");
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationDynamics                      diabatic\n");
        _NAFTW_DYNAMICS_->representation = _REPRESENTATION_DIABATIC;
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Diabatic representation is not supported\n");
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    } else if(strncmp("adiabatic",buffer,10) == 0) {
        if(flag_print) printf("RepresentationDynamics                      adiabatic\n");
        _NAFTW_DYNAMICS_->representation = _REPRESENTATION_ADIABATIC;
    } else if(strncmp("nonadc-diabatic",buffer,15) == 0) {
        if(flag_print) printf("RepresentationDynamics                      nonadc-diabatic\n");
        _NAFTW_DYNAMICS_->representation = _REPRESENTATION_NONADC_DIABATIC;
    } else {
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): RepresentationDynamics not supported\n");
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _NAFTW_SETUP_->representationDynamics = _NAFTW_DYNAMICS_->representation;
    
    signalRead = fscanf(fp, "RepresentationElectronicDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Cannot read the electronic dynamics representation\n");
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            diabatic\n");
        _NAFTW_DYNAMICS_->electronicRepresentation = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,10) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            adiabatic\n");
        _NAFTW_DYNAMICS_->electronicRepresentation = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): RepresentationElectronicDynamics not supported\n");
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _NAFTW_SETUP_->representationDynamicsElectronic = _NAFTW_DYNAMICS_->electronicRepresentation;

    // signalRead = fscanf(fp, "Gamma = %lf\n", &(_NAFTW_DYNAMICS_->gamma));
    // if(signalRead != 1) {
    //     if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Cannot read the mean-field gamma\n");
    //     if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
    //     exit(1);
    // }
    // if(flag_print) printf("Gamma                                      %lf\n", _NAFTW_DYNAMICS_->gamma);
    _NAFTW_DYNAMICS_->gamma = 1.0/3.0;
    
    signalRead = fscanf(fp, "Diabatic_constant_couplings = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Cannot read the Diabatic_constant_couplings switch\n");
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("false",buffer,6) == 0) {
        if(flag_print) printf("Diabatic_constant_couplings                                 no\n");
        _NAFTW_DYNAMICS_->switchDiabConstCp = 0;
    } else if(strncmp("true",buffer,5) == 0) {
        if(flag_print) printf("Diabatic_constant_couplings                                 yes\n");
        if(flag_print) printf("[INFO] Counting only diagonal dV under diabatic representation.\n");
        _NAFTW_DYNAMICS_->switchDiabConstCp = 1;
    } else {
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Diabatic_constant_couplings switch not supported\n");
        if(flag_print) printf("[ERROR] naftw_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    fclose(fp);
    return;
}

void host_naftw_dynamics_deallocator(
    void* dynamics
) {
    free(dynamics); dynamics = NULL;
    return;
}

void host_naftw_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    // Nothing is done.
    return;
}
