/**
 * @file host_equilibrium_classical_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the equilibrium classical nuclear initial condition functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/nic/equilibrium_classical_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _EQUILIBRIUM_CLASSICAL_NIC_ ((struct equilibrium_classical_nic*)nic)
#define _EQUILIBRIUM_CLASSICAL_SETUP_ ((struct setup_definition*)setup)

void* host_equilibrium_classical_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_HOST_(nic,void,1,sizeof(struct equilibrium_classical_nic))
    return nic;
}

void host_equilibrium_classical_nic_parser(
    char* nic_file,
    void* setup,
    void* system,
    void* nic,
    int flag_print
) {
    
    if(flag_print) printf("-------- NIC phase equilibrium_classical -------\n");

    _EQUILIBRIUM_CLASSICAL_SETUP_->nuclearInitialConditionSize = sizeof(struct equilibrium_classical_nic);

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(nic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot open the file %s\n", nic_file);
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    _EQUILIBRIUM_CLASSICAL_NIC_->nN = _EQUILIBRIUM_CLASSICAL_SETUP_->nN;

    double* betaList = (double*)malloc(_EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
    double* freqList = (double*)malloc(_EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
    double* massList = (double*)malloc(_EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
    
    _EQUILIBRIUM_CLASSICAL_NIC_->sqrtAlphaList = (double*)malloc(_EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
    _EQUILIBRIUM_CLASSICAL_NIC_->sqrtQcfList = (double*)malloc(_EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
    _EQUILIBRIUM_CLASSICAL_NIC_->positionList = (double*)malloc(_EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
    _EQUILIBRIUM_CLASSICAL_NIC_->momentumList = (double*)malloc(_EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));

    signalRead = fscanf(fp, "Betatype = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Betatype\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Betatype                                 diy\n");
        signalRead = fscanf(fp,"Betalist\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Betalist\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",betaList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Betalist\n");
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }

    } else if(strncmp("system",buffer,6) == 0) {

        if(flag_print) printf("Betatype                                 system\n");
        if(_EQUILIBRIUM_CLASSICAL_SETUP_->device_systemBeta == NULL) {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Betatype: system not supported\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        } else {
            memcpy(betaList, _EQUILIBRIUM_CLASSICAL_SETUP_->host_systemBeta(system), _EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
        }

    } else {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Betatype not supported\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("betaList\n");
    for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
        if(flag_print) printf("%le ", betaList[i]);
    }
    if(flag_print) printf("\n");

    signalRead = fscanf(fp, "Freqtype = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Freqtype\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Freqtype                                diy\n");
        signalRead = fscanf(fp,"Freqlist\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Freqlist\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",freqList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Freqlist\n");
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }

    } else if(strncmp("system",buffer,6) == 0) {

        if(flag_print) printf("Freqtype                                system\n");
        if(_EQUILIBRIUM_CLASSICAL_SETUP_->host_systemFrequency == NULL) {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Freqtype: system not supported\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        } else {
            memcpy(freqList, _EQUILIBRIUM_CLASSICAL_SETUP_->host_systemFrequency(system), _EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));
        }

    } else {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Freqtype not supported\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("freqList\n");
    for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
        if(flag_print) printf("%le ", freqList[i]);
    }
    if(flag_print) printf("\n");

    signalRead = fscanf(fp, "Masstype = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Masstype\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Masstype                               diy\n");
        signalRead = fscanf(fp,"Masslist\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Masslist\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",massList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Masslist\n");
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }

    } else if(strncmp("system",buffer,6) == 0) {

        if(flag_print) printf("Masstype                               system\n");
        memcpy(massList, _EQUILIBRIUM_CLASSICAL_SETUP_->host_systemMass(system), _EQUILIBRIUM_CLASSICAL_NIC_->nN*sizeof(double));

    } else {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Masstype not supported\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("massList\n");
    for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
        if(flag_print) printf("%le ", massList[i]);
    }
    if(flag_print) printf("\n");

    for(int nk = 0; nk < _EQUILIBRIUM_CLASSICAL_NIC_->nN; nk++) {
        _EQUILIBRIUM_CLASSICAL_NIC_->sqrtAlphaList[nk] = sqrt(massList[nk]*freqList[nk]);
        _EQUILIBRIUM_CLASSICAL_NIC_->sqrtQcfList[nk] = sqrt(betaList[nk]*freqList[nk]); // ! where the original form of sqrt(qcf) = \sqrt(2 tanh u/2) and the Q(u) = u/qcf.
    }

    signalRead = fscanf(fp,"Coordinate_type = %s\n",buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Coordinate_type\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Coordinate_type                          diy\n");
        signalRead = fscanf(fp,"Coordinate\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Coordinate\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",_EQUILIBRIUM_CLASSICAL_NIC_->positionList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Coordinate\n");
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
    } else if(strncmp("system",buffer,6) == 0) {
            
        if(flag_print) printf("Coordinate_type                          system\n");
        if(_EQUILIBRIUM_CLASSICAL_SETUP_->systemCategory == 1) {
            for(int nk = 0; nk < _EQUILIBRIUM_CLASSICAL_NIC_->nN; nk++)
                _EQUILIBRIUM_CLASSICAL_NIC_->positionList[nk] = 0.0;
        } else if(_EQUILIBRIUM_CLASSICAL_SETUP_->systemCategory == 2) {
            // * pass. This is the pure electronic system.
        } else {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Coordinate_type: system not supported\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    
    } else {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Coordinate_type not supported\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp,"Momentum_type = %s\n",buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Momentum_type\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(strncmp("diy",buffer,3) == 0) {

        if(flag_print) printf("Momentum_type                           diy\n");
        signalRead = fscanf(fp,"Momentum\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Momentum\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _EQUILIBRIUM_CLASSICAL_NIC_->nN; i++) {
            signalRead = fscanf(fp,"%lf ",_EQUILIBRIUM_CLASSICAL_NIC_->momentumList + i);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Cannot read the Momentum\n");
                if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
    } else if(strncmp("system",buffer,6) == 0) {
            
        if(flag_print) printf("Momentum_type                           system\n");
        if(_EQUILIBRIUM_CLASSICAL_SETUP_->systemCategory == 1) {
            for(int nk = 0; nk < _EQUILIBRIUM_CLASSICAL_NIC_->nN; nk++)
                _EQUILIBRIUM_CLASSICAL_NIC_->momentumList[nk] = 0.0;
        } else if(_EQUILIBRIUM_CLASSICAL_SETUP_->systemCategory == 2) {
            // * pass. This is the pure electronic system.
        } else {
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Momentum_type: system not supported\n");
            if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
            exit(1);
        }
    
    } else {
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Momentum_type not supported\n");
        if(flag_print) printf("[ERROR] equilibrium_classical_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    _SAFE_FREE(betaList);
    _SAFE_FREE(freqList);
    _SAFE_FREE(massList);
    fclose(fp);
    
    return;

}

void host_equilibrium_classical_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->sqrtAlphaList);
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->sqrtQcfList);
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->positionList);
    _SAFE_FREE(_EQUILIBRIUM_CLASSICAL_NIC_->momentumList);
    free(_EQUILIBRIUM_CLASSICAL_NIC_); nic = NULL;
    return;
}

void host_equilibrium_classical_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    // nothing is done.
    return;
}