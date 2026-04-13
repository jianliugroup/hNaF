/**
 * @file host_from_file_nic.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the from-file nuclear initial condition functions on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/nic/from_file_nic.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _FROM_FILE_NIC_ ((struct from_file_nic*)nic)
#define _FROM_FILE_SETUP_ ((struct setup_definition*)setup)

void* host_from_file_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_HOST_(nic,void,1,sizeof(struct from_file_nic))
    return nic;
}

void host_from_file_nic_parser(
    char* nic_file,
    void* setup,
    void* system,
    void* nic,
    int flag_print
) {
    
    if(flag_print) printf("-------- NIC phase from_file -------\n");

    _FROM_FILE_SETUP_->nuclearInitialConditionSize = sizeof(struct from_file_nic);

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // Open the file
    fp = fopen(nic_file, "r");
    if(fp == NULL) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot open the file %s\n", nic_file);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    _FROM_FILE_NIC_->nN = _FROM_FILE_SETUP_->nN;
    _FROM_FILE_NIC_->ndph = _FROM_FILE_SETUP_->ndph;
    _FROM_FILE_NIC_->nicpb = _FROM_FILE_SETUP_->nicpb;

    _SAFE_MALLOC_HOST_(
        _FROM_FILE_NIC_->icList,
        double,
        _FROM_FILE_NIC_->ndph
            * _FROM_FILE_NIC_->nicpb
            * 2
            * _FROM_FILE_NIC_->nN,
        sizeof(double)
    );
    
    signalRead = fscanf(fp, "File = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot read the name of the file (File)\n");
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("File = %s\n", buffer);

    FILE* fp_nic = fopen(buffer, "rb");
    if(fp_nic == NULL) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot open the file %s\n", buffer);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    signalRead = fseek(
        fp_nic,
        _FROM_FILE_SETUP_->MPI_rank
            * _FROM_FILE_NIC_->ndph
            * _FROM_FILE_NIC_->nicpb
            * 2
            * _FROM_FILE_NIC_->nN
            * sizeof(double),
        SEEK_SET
    );
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot seek to the position of thread %d in the file %s\n", _FROM_FILE_SETUP_->MPI_rank, buffer);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    size_t nread = fread(
        _FROM_FILE_NIC_->icList,
        sizeof(double),
        _FROM_FILE_NIC_->ndph
            * _FROM_FILE_NIC_->nicpb
            * 2
            * _FROM_FILE_NIC_->nN,
        fp_nic
    );
    if(nread != _FROM_FILE_NIC_->ndph
        * _FROM_FILE_NIC_->nicpb
        * 2
        * _FROM_FILE_NIC_->nN) {
        if(flag_print) printf("[ERROR] from_file_parser(): Cannot read the initial condition data from the file %s\n", buffer);
        if(flag_print) printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    fclose(fp_nic);
    fclose(fp);
    
    return;

}

void host_from_file_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_FROM_FILE_NIC_->icList);
    free(_FROM_FILE_NIC_); nic = NULL;
    return;
}

void host_from_file_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    // nothing is done.
    return;
}