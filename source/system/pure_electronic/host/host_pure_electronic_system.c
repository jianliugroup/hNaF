/**
 * @file host_pure_electronic_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines pure electronic system functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/system/pure_electronic_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _PURE_ELECTRONIC_SYSTEM_ ((struct pure_electronic_system*)system)
#define _PURE_ELECTRONIC_SETUP_ ((struct setup_definition*)setup)

void* host_pure_electronic_system_allocator() {
    void* system;
    _SAFE_MALLOC_HOST_(system,void,1,sizeof(struct pure_electronic_system));
    return system;
}

void host_pure_electronic_system_parser(
    char* system_file,
    void* setup,
    void* system,
    int flag_print
) {

    if(flag_print) printf("---------- System phase pure_electronic ----------\n");

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // define the system size
    _PURE_ELECTRONIC_SETUP_->systemSize = sizeof(struct pure_electronic_system);

    fp = fopen(system_file, "r");
    if (fp == NULL) {
        if(flag_print) printf("[ERROR] pure_electronic_parser(): cannot open the system file\n");
        if(flag_print) printf("[ERROR] pure_electronic_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "Number_of_electronic_states = %d\n", &(_PURE_ELECTRONIC_SETUP_->nF));
    if (signalRead != 1) {
        if(flag_print) printf("[ERROR] pure_electronic_parser(): cannot read the number of electronic states with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] pure_electronic_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_electronic_states                %d\n",_PURE_ELECTRONIC_SETUP_->nF);
    _PURE_ELECTRONIC_SYSTEM_->nF = _PURE_ELECTRONIC_SETUP_->nF;
    
    // * The usual parser of nN is commented out as the number of nuclear DOFs is not needed in the pure electronic system.
    _PURE_ELECTRONIC_SETUP_->nN = 0;

    _PURE_ELECTRONIC_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
    if(flag_print) printf("RepresentationSystem                       DIABATIC\n");

    _SAFE_MALLOC_HOST_(_PURE_ELECTRONIC_SYSTEM_->systemHamiltonian,dcmplx,_PURE_ELECTRONIC_SETUP_->nF*_PURE_ELECTRONIC_SETUP_->nF,sizeof(dcmplx));
    fscanf(fp, "System_Hamiltonian\n");
    double buffer_real, buffer_imag;
    for(int em = 0; em < _PURE_ELECTRONIC_SETUP_->nF; em++) {
        for(int en = 0; en < _PURE_ELECTRONIC_SETUP_->nF; en++) {
            signalRead = fscanf(fp, "%lf %lf ", &buffer_real, &buffer_imag);
            if (signalRead != 2) {
                if(flag_print) printf("[ERROR] pure_electronic_parser(): cannot read the system Hamiltonian with signalRead %d.\n", signalRead);
                if(flag_print) printf("[ERROR] pure_electronic_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            _PURE_ELECTRONIC_SYSTEM_->systemHamiltonian[em*_PURE_ELECTRONIC_SETUP_->nF+en] = buffer_real + buffer_imag*I;
        } fscanf(fp, "\n");
    }
    if(flag_print) printf("System_Hamiltonian\n");
    for(int em = 0; em < _PURE_ELECTRONIC_SETUP_->nF; em++) {
        for(int en = 0; en < _PURE_ELECTRONIC_SETUP_->nF; en++) {
            if(flag_print) printf("%+le%+leI ", creal(_PURE_ELECTRONIC_SYSTEM_->systemHamiltonian[em*_PURE_ELECTRONIC_SETUP_->nF+en]), cimag(_PURE_ELECTRONIC_SYSTEM_->systemHamiltonian[em*_PURE_ELECTRONIC_SETUP_->nF+en]));
        } if(flag_print) printf("\n");
    }

    fclose(fp);
    return;
}

void host_pure_electronic_system_deallocator(
    void* system
) {
    _SAFE_FREE(_PURE_ELECTRONIC_SYSTEM_->systemHamiltonian);
    free(_PURE_ELECTRONIC_SYSTEM_); system = NULL;
    return;
}

void host_pure_electronic_system_broadcaster(
    void* system_src,
    void* system_dst
) {
    // Nothing is done as in the cache mode on the common heterogeneous platformss there is no operation required on host.
    return;
}

double* host_pure_electronic_system_frequency(void* system) {
    return NULL;    // * Nothing is returned since the pure electronic system does not have any nuclear HO frequency.
}

double* host_pure_electronic_system_beta(void* system) {
    return NULL;    // * Nothing is returned since the pure electronic system does not have any bath.
}

double* host_pure_electronic_system_mass(void* system) {
    return NULL;    // * Nothing is returned since the pure electronic system does not have any mass.
}
