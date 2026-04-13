/**
 * @file host_msmash_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the MS-MASH dynamics function on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/dynamics/msmash_dynamics.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MSMASH_DYNAMICS_ ((struct msmash_dynamics*)dynamics)
#define _MSMASH_SETUP_ ((struct setup_definition*)setup)

void* host_msmash_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_HOST_(dynamics,void,1,sizeof(struct msmash_dynamics));
    return dynamics;
}

void host_msmash_dynamics_parser(
    char* dynamics_file,
    void* setup,
    void* dynamics,
    int flag_print
) {
    
    _MSMASH_SETUP_->switchASDiagonalSampler = 0;
    _MSMASH_SETUP_->switchCSDMInitializer = 0;
    _MSMASH_SETUP_->switchNAFSHInitializer = 0;

    if(flag_print) printf("------------ Dynamics phase msmash ------------\n");

    _MSMASH_SETUP_->dynamicsSize = sizeof(struct msmash_dynamics);
    _MSMASH_DYNAMICS_->nF = _MSMASH_SETUP_->nF;
    _MSMASH_DYNAMICS_->nN = _MSMASH_SETUP_->nN;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(dynamics_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Cannot open the file %s\n", dynamics_file);
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Cannot read the dynamics representation\n");
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationDynamics                      diabatic\n");
        _MSMASH_DYNAMICS_->representation = _REPRESENTATION_DIABATIC;
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Diabatic representation is not supported\n");
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    } else if(strncmp("adiabatic",buffer,10) == 0) {
        if(flag_print) printf("RepresentationDynamics                      adiabatic\n");
        _MSMASH_DYNAMICS_->representation = _REPRESENTATION_ADIABATIC;
    } else if(strncmp("nonadc-diabatic",buffer,15) == 0) {
        if(flag_print) printf("RepresentationDynamics                      nonadc-diabatic\n");
        _MSMASH_DYNAMICS_->representation = _REPRESENTATION_NONADC_DIABATIC;
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Quasi-diabatic representation is not supported\n");
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): RepresentationDynamics not supported\n");
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MSMASH_SETUP_->representationDynamics = _MSMASH_DYNAMICS_->representation;
    
    signalRead = fscanf(fp, "RepresentationElectronicDynamics = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Cannot read the electronic dynamics representation\n");
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            diabatic\n");
        _MSMASH_DYNAMICS_->electronicRepresentation = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,10) == 0) {
        if(flag_print) printf("RepresentationElectronicDynamics            adiabatic\n");
        _MSMASH_DYNAMICS_->electronicRepresentation = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): RepresentationElectronicDynamics not supported\n");
        if(flag_print) printf("[ERROR] msmash_dynamics_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _MSMASH_SETUP_->representationDynamicsElectronic = _MSMASH_DYNAMICS_->electronicRepresentation;

    fclose(fp);
    return;
}

void host_msmash_dynamics_deallocator(
    void* dynamics
) {
    free(dynamics); dynamics = NULL;
    return;
}

void host_msmash_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    // Nothing is done.
    return;
}
