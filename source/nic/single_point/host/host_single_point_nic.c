/**
 * @file host_single_point_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the single-point wigner nuclear initial condition functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/nic/single_point_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _SINGLE_POINT_NIC_ ((struct single_point_nic*)nic)
#define _SINGLE_POINT_SETUP_ ((struct setup_definition*)setup)

void* host_single_point_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_HOST_(nic,void,1,sizeof(struct single_point_nic))
    return nic;
}

void host_single_point_nic_parser(
    char* nic_file,
    void* setup,
    void* system,
    void* nic,
    int flag_print
) {
    
    if(flag_print) printf("-------- NIC phase single_point -------\n");

    _SINGLE_POINT_SETUP_->nuclearInitialConditionSize = sizeof(struct single_point_nic);

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(nic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] single_point_parser(): Cannot open the file %s\n", nic_file);
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    _SINGLE_POINT_NIC_->nN = _SINGLE_POINT_SETUP_->nN;

    _SINGLE_POINT_NIC_->positionList = (double*)malloc(_SINGLE_POINT_NIC_->nN*sizeof(double));
    _SINGLE_POINT_NIC_->momentumList = (double*)malloc(_SINGLE_POINT_NIC_->nN*sizeof(double));

    signalRead = fscanf(fp,"Coordinate_type = %s\n",buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the Coordinate_type\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Coordinate_type                          diy\n");
        signalRead = fscanf(fp,"Coordinate\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the Coordinate\n");
            if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _SINGLE_POINT_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",_SINGLE_POINT_NIC_->positionList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the Coordinate\n");
                if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
    } else if(strncmp("system",buffer,6) == 0) {
            
        if(flag_print) printf("Coordinate_type                          system\n");
        if(_SINGLE_POINT_SETUP_->systemCategory == 1) {
            for(int nk = 0; nk < _SINGLE_POINT_NIC_->nN; nk++)
                _SINGLE_POINT_NIC_->positionList[nk] = 0.0;
        } else if(_SINGLE_POINT_SETUP_->systemCategory == 2) {
            // * pass. This is the pure electronic system.
        } else {
            if(flag_print) printf("[ERROR] single_point_parser(): Coordinate_type: system not supported\n");
            if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    
    } else {
        if(flag_print) printf("[ERROR] single_point_parser(): Coordinate_type not supported\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp,"Momentum_type = %s\n",buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the Momentum_type\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Momentum_type                           diy\n");
        signalRead = fscanf(fp,"Momentum\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the Momentum\n");
            if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _SINGLE_POINT_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",_SINGLE_POINT_NIC_->momentumList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] single_point_parser(): Cannot read the Momentum\n");
                if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
    } else if(strncmp("system",buffer,6) == 0) {
            
        if(flag_print) printf("Momentum_type                           system\n");
        if(_SINGLE_POINT_SETUP_->systemCategory == 1) {
            for(int nk = 0; nk < _SINGLE_POINT_NIC_->nN; nk++)
                _SINGLE_POINT_NIC_->momentumList[nk] = 0.0;
        } else if(_SINGLE_POINT_SETUP_->systemCategory == 2) {
            // * pass. This is the pure electronic system.
        } else {
            if(flag_print) printf("[ERROR] single_point_parser(): Momentum_type: system not supported\n");
            if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    
    } else {
        if(flag_print) printf("[ERROR] single_point_parser(): Momentum_type not supported\n");
        if(flag_print) printf("[ERROR] single_point_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    fclose(fp);
    
    return;

}

void host_single_point_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_SINGLE_POINT_NIC_->positionList);
    _SAFE_FREE(_SINGLE_POINT_NIC_->momentumList);
    free(_SINGLE_POINT_NIC_); nic = NULL;
    return;
}

void host_single_point_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    // nothing is done.
    return;
}