/**
 * @file host_from_file_eic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the from_file electronic initial condition functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/eic/from_file_eic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _FROM_FILE_EIC_ ((struct from_file_eic*)eic)
#define _FROM_FILE_SETUP_ ((struct setup_definition*)setup)

void* host_from_file_eic_allocator() {
    void* eic;
    _SAFE_MALLOC_HOST_(eic,void,1,sizeof(struct from_file_eic))
    return eic;
}

void host_from_file_eic_parser(
    char* eic_file,
    void* setup,
    void* eic,
    int flag_print
) {
    
    if(flag_print) printf("------------ EIC phase from_file ------------\n");

    _FROM_FILE_SETUP_->electronicInitialConditionSize = sizeof(struct from_file_eic);
    _FROM_FILE_EIC_->nF = _FROM_FILE_SETUP_->nF;

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(eic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot open the file %s\n", eic_file);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "RepresentationInitialCondition = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot read the electronic initial condition representation\n");
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diabatic",buffer,8) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          diabatic\n");
        _FROM_FILE_SETUP_->representationInitialCondition = _REPRESENTATION_DIABATIC;
    } else if(strncmp("adiabatic",buffer,9) == 0) {
        if(flag_print) printf("RepresentationInitialCondition          adiabatic\n");
        _FROM_FILE_SETUP_->representationInitialCondition = _REPRESENTATION_ADIABATIC;
    } else {
        if(flag_print) printf("[ERROR] from_file_parser(): RepresentationInitialCondition not supported\n");
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    _FROM_FILE_EIC_->representation = _FROM_FILE_SETUP_->representationInitialCondition;
    
    _FROM_FILE_EIC_->nF = _FROM_FILE_SETUP_->nF;
    _FROM_FILE_EIC_->ndph = _FROM_FILE_SETUP_->ndph;
    _FROM_FILE_EIC_->nicpb = _FROM_FILE_SETUP_->nicpb;

    _SAFE_MALLOC_HOST_(
        _FROM_FILE_EIC_->icList,
        double,
        _FROM_FILE_EIC_->ndph
            * _FROM_FILE_EIC_->nicpb
            * _FROM_FILE_EIC_->nF
            * 2,
        sizeof(double)
    );

    signalRead = fscanf(fp, "File = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot read the name of the file (File)\n");
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("File = %s\n", buffer);

    FILE* fp_eic = fopen(buffer, "rb");
    if(fp_eic == NULL) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot open the file %s\n", buffer);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    signalRead = fseek(
        fp_eic,
        _FROM_FILE_SETUP_->MPI_rank
            * _FROM_FILE_EIC_->ndph
            * _FROM_FILE_EIC_->nicpb
            * 2
            * _FROM_FILE_EIC_->nF
            * sizeof(double),
        SEEK_SET
    );
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot seek to the position of thread %d in the file %s\n", _FROM_FILE_SETUP_->MPI_rank, buffer);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    size_t nread = fread(
        _FROM_FILE_EIC_->icList,
        sizeof(double),
        _FROM_FILE_EIC_->ndph
            * _FROM_FILE_EIC_->nicpb
            * 2
            * _FROM_FILE_EIC_->nF,
        fp_eic
    );
    if(nread != _FROM_FILE_EIC_->ndph
        * _FROM_FILE_EIC_->nicpb
        * 2
        * _FROM_FILE_EIC_->nF) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot read the initial condition data from the file %s\n", buffer);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }


    signalRead = fscanf(fp, "Density_matrix_mode = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot read the density matrix mode\n");
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("single_state",buffer,12) == 0) {
        if(flag_print) printf("Density_matrix_mode                        single_state\n");
        signalRead = fscanf(fp, "Initial_state = %d\n", &(_FROM_FILE_SETUP_->initialState));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] from_file_parser(): Cannot read the initial state\n");
            if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Initial_state                              %d\n", _FROM_FILE_SETUP_->initialState);
        
        _FROM_FILE_EIC_->initialDensityMatrix = (dcmplx*)malloc(sizeof(dcmplx)*_FROM_FILE_SETUP_->nF*_FROM_FILE_SETUP_->nF);
        for(int i = 0; i < _FROM_FILE_SETUP_->nF; i++) {
            for(int j = 0; j < _FROM_FILE_SETUP_->nF; j++) {
                _FROM_FILE_EIC_->initialDensityMatrix[_FROM_FILE_SETUP_->nF*i+j] = 0.0;
            }
        }
        _FROM_FILE_EIC_->initialDensityMatrix[_FROM_FILE_SETUP_->nF*_FROM_FILE_SETUP_->initialState+_FROM_FILE_SETUP_->initialState] = 1.0;

    } else if(strncmp("density_matrix",buffer,11) == 0) {
        if(flag_print) printf("[ERROR] from_file_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        if(flag_print) printf("[ERROR] from_file_parser(): Density_matrix_mode not supported\n");
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    fclose(fp_eic);
    fclose(fp);

    return;

}

void host_from_file_eic_deallocator(
    void* eic
) {
    _SAFE_FREE(_FROM_FILE_EIC_->icList);
    _SAFE_FREE(_FROM_FILE_EIC_->initialDensityMatrix);
    free(_FROM_FILE_EIC_); eic = NULL;
    return;
}

void host_from_file_eic_broadcaster(
    void* eic_src,
    void* eic_dst
) {
    // Nothing is done.
    return;
}
