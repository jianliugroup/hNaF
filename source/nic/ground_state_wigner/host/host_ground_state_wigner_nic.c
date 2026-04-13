/**
 * @file host_ground_state_wigner_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the ground_state wigner nuclear initial condition functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/nic/ground_state_wigner_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _GROUND_STATE_WIGNER_NIC_ ((struct ground_state_wigner_nic*)nic)
#define _GROUND_STATE_WIGNER_SETUP_ ((struct setup_definition*)setup)

void* host_ground_state_wigner_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_HOST_(nic,void,1,sizeof(struct ground_state_wigner_nic))
    return nic;
}

void host_ground_state_wigner_nic_parser(
    char* nic_file,
    void* setup,
    void* system,
    void* nic,
    int flag_print
) {
    
    if(flag_print) printf("-------- NIC phase ground_state_wigner -------\n");

    _GROUND_STATE_WIGNER_SETUP_->nuclearInitialConditionSize = sizeof(struct ground_state_wigner_nic);

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(nic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot open the file %s\n", nic_file);
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    _GROUND_STATE_WIGNER_NIC_->nN = _GROUND_STATE_WIGNER_SETUP_->nN;

    double* freqList = (double*)malloc(_GROUND_STATE_WIGNER_NIC_->nN*sizeof(double));
    double* massList = (double*)malloc(_GROUND_STATE_WIGNER_NIC_->nN*sizeof(double));
    
    _GROUND_STATE_WIGNER_NIC_->sqrtAlphaList = (double*)malloc(_GROUND_STATE_WIGNER_NIC_->nN*sizeof(double));
    _GROUND_STATE_WIGNER_NIC_->positionList = (double*)malloc(_GROUND_STATE_WIGNER_NIC_->nN*sizeof(double));
    _GROUND_STATE_WIGNER_NIC_->momentumList = (double*)malloc(_GROUND_STATE_WIGNER_NIC_->nN*sizeof(double));

    signalRead = fscanf(fp, "Freqtype = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Freqtype\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Freqtype                                diy\n");
        signalRead = fscanf(fp,"Freqlist\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Freqlist\n");
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _GROUND_STATE_WIGNER_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",freqList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Freqlist\n");
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }

    } else if(strncmp("system",buffer,6) == 0) {

        if(flag_print) printf("Freqtype                                system\n");
        if(_GROUND_STATE_WIGNER_SETUP_->host_systemFrequency == NULL) {
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Freqtype: system not supported\n");
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
            exit(1);
        } else {
            memcpy(freqList, _GROUND_STATE_WIGNER_SETUP_->host_systemFrequency(system), _GROUND_STATE_WIGNER_NIC_->nN*sizeof(double));
        }

    } else {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Freqtype not supported\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("freqList\n");
    for(int i = 0; i < _GROUND_STATE_WIGNER_NIC_->nN; i++) {
        if(flag_print) printf("%le ", freqList[i]);
    }
    if(flag_print) printf("\n");

    signalRead = fscanf(fp, "Masstype = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Masstype\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Masstype                               diy\n");
        signalRead = fscanf(fp,"Masslist\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Masslist\n");
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _GROUND_STATE_WIGNER_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",massList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Masslist\n");
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }

    } else if(strncmp("system",buffer,6) == 0) {

        if(flag_print) printf("Masstype                               system\n");
        memcpy(massList, _GROUND_STATE_WIGNER_SETUP_->host_systemMass(system), _GROUND_STATE_WIGNER_NIC_->nN*sizeof(double));

    } else {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Masstype not supported\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("massList\n");
    for(int i = 0; i < _GROUND_STATE_WIGNER_NIC_->nN; i++) {
        if(flag_print) printf("%le ", massList[i]);
    }
    if(flag_print) printf("\n");

    for(int nk = 0; nk < _GROUND_STATE_WIGNER_NIC_->nN; nk++) {
        _GROUND_STATE_WIGNER_NIC_->sqrtAlphaList[nk] = sqrt(massList[nk]*freqList[nk]);
    }

    signalRead = fscanf(fp,"Coordinate_type = %s\n",buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Coordinate_type\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Coordinate_type                          diy\n");
        signalRead = fscanf(fp,"Coordinate\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Coordinate\n");
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _GROUND_STATE_WIGNER_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",_GROUND_STATE_WIGNER_NIC_->positionList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Coordinate\n");
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
    } else if(strncmp("system",buffer,6) == 0) {
            
        if(flag_print) printf("Coordinate_type                          system\n");
        if(_GROUND_STATE_WIGNER_SETUP_->systemCategory == 1) {
            for(int nk = 0; nk < _GROUND_STATE_WIGNER_NIC_->nN; nk++)
                _GROUND_STATE_WIGNER_NIC_->positionList[nk] = 0.0;
        } else if(_GROUND_STATE_WIGNER_SETUP_->systemCategory == 2) {
            // * pass. This is the pure electronic system.
        } else {
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Coordinate_type: system not supported\n");
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    
    } else {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Coordinate_type not supported\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp,"Momentum_type = %s\n",buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Momentum_type\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Momentum_type                           diy\n");
        signalRead = fscanf(fp,"Momentum\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Momentum\n");
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _GROUND_STATE_WIGNER_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",_GROUND_STATE_WIGNER_NIC_->momentumList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Cannot read the Momentum\n");
                if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
    } else if(strncmp("system",buffer,6) == 0) {
            
        if(flag_print) printf("Momentum_type                           system\n");
        if(_GROUND_STATE_WIGNER_SETUP_->systemCategory == 1) {
            for(int nk = 0; nk < _GROUND_STATE_WIGNER_NIC_->nN; nk++)
                _GROUND_STATE_WIGNER_NIC_->momentumList[nk] = 0.0;
        } else if(_GROUND_STATE_WIGNER_SETUP_->systemCategory == 2) {
            // * pass. This is the pure electronic system.
        } else {
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Momentum_type: system not supported\n");
            if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    
    } else {
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Momentum_type not supported\n");
        if(flag_print) printf("[ERROR] ground_state_wigner_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    _SAFE_FREE(freqList);
    _SAFE_FREE(massList);
    fclose(fp);
    
    return;

}

void host_ground_state_wigner_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_GROUND_STATE_WIGNER_NIC_->sqrtAlphaList);
    _SAFE_FREE(_GROUND_STATE_WIGNER_NIC_->positionList);
    _SAFE_FREE(_GROUND_STATE_WIGNER_NIC_->momentumList);
    free(_GROUND_STATE_WIGNER_NIC_); nic = NULL;
    return;
}

void host_ground_state_wigner_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    // nothing is done.
    return;
}