/**
 * @file host_nuclear_tcf.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the nuclear tcf on host
 * @version 1.0
 * 
 * @copyright Peking University 2024
 */

#include "../../../../include/tcf/nuclear_tcf.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _NUCLEAR_TCF_ ((struct nuclear_tcf*)tcf)
#define _NUCLEAR_SETUP_ ((struct setup_definition*)setup)

void* host_nuclear_tcf_allocator() {
    void* tcf;
    _SAFE_MALLOC_HOST_(tcf,void,1,sizeof(struct nuclear_tcf));
    return tcf;
}

void host_nuclear_tcf_parser(
    FILE* tcf_fp,
    void* setup,
    void* tcf,
    int iTCF,
    int flag_print
) {
    if(flag_print) printf("------------ %d TCF phase nuclear ------------\n", iTCF);

    _NUCLEAR_SETUP_->correlationFunctionSize[iTCF] = sizeof(struct nuclear_tcf);

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    if(tcf_fp == NULL) {
        if(flag_print) printf("[ERROR] nuclear_parser(): Cannot open the file.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(tcf_fp, "nuclear\n");
    if(signalRead != 0) {
        if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the keyword 'nuclear'.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    signalRead = fscanf(tcf_fp, "Number_of_nuclear_TCFs = %d\n", &(_NUCLEAR_TCF_->ntcfs));
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the number of nuclear TCFs.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_nuclear_TCFs                       %d\n", _NUCLEAR_TCF_->ntcfs);

    if(iTCF == 0) {
        _NUCLEAR_SETUP_->listTCFSize[iTCF] = _NUCLEAR_TCF_->ntcfs;
    } else if (iTCF < 0) {
        if(flag_print) printf("[ERROR] nuclear_parser(): iTCF is less than 0.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    } else {
        _NUCLEAR_SETUP_->listTCFSize[iTCF] = _NUCLEAR_SETUP_->listTCFSize[iTCF-1] + _NUCLEAR_TCF_->ntcfs;
    }

    _SAFE_MALLOC_HOST_(_NUCLEAR_TCF_->list_category, int, _NUCLEAR_TCF_->ntcfs, sizeof(int));
    _SAFE_MALLOC_HOST_(_NUCLEAR_TCF_->list_mode, int, _NUCLEAR_TCF_->ntcfs, sizeof(int));

    signalRead = fscanf(tcf_fp, "Type_category = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the type category.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Type_category                               %s\n", buffer);

    if(strncmp("same",buffer,4) == 0) {
        
        // the category is all the same
        signalRead = fscanf(tcf_fp, "Category = %d\n", &(_NUCLEAR_TCF_->list_category[0]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the category.\n");
            if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Category                                    %d\n", _NUCLEAR_TCF_->list_category[0]);
        for(int i = 1; i < _NUCLEAR_TCF_->ntcfs; i++) {
            _NUCLEAR_TCF_->list_category[i] = _NUCLEAR_TCF_->list_category[0];
        }

    } else if(strncmp("diy",buffer,3) == 0) {
        
        // we have to diy different categories.
        // Positive for coordinate and negative for momentum
        // Absolute value for x^|n| (n>0) or p^|n| (n<0)
        signalRead = fscanf(tcf_fp,"Category_list\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the category list.\n");
            if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _NUCLEAR_TCF_->ntcfs; i++) {
            signalRead = fscanf(tcf_fp, "%d ", &(_NUCLEAR_TCF_->list_category[i]));
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the category for nuclear TCF %d.\n",i);
                if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
        if(flag_print) {
            if(flag_print) printf("Category_list\n");
            for(int i = 0; i < _NUCLEAR_TCF_->ntcfs; i++) {
                if(flag_print) printf("%d ", _NUCLEAR_TCF_->list_category[i]);
            } printf("\n");
        }

    } else {
        if(flag_print) printf("[ERROR] nuclear_parser(): The type of category is not recognized.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    }


    signalRead = fscanf(tcf_fp, "Type_mode = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the type mode.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Type_mode                                   %s\n", buffer);
    if(strncmp("all",buffer,3) == 0) {
        
        // all nuclear modes participate in the TCF
        if(_NUCLEAR_TCF_->ntcfs != _NUCLEAR_SETUP_->nN) {
            if(flag_print) printf("[ERROR] nuclear_parser(): The number of nuclear TCFs is not equal to the number of nuclear modes.\n");
            if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int intcf = 0; intcf < _NUCLEAR_TCF_->ntcfs; intcf++) {
            _NUCLEAR_TCF_->list_mode[intcf] = intcf;
        }

    } else if(strncmp("diy",buffer,3) == 0) {
        
        // we have to diy different modes
        signalRead = fscanf(tcf_fp,"Mode_list\n");
        if(signalRead != 0) {
            if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the mode list.\n");
            if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        for(int i = 0; i < _NUCLEAR_TCF_->ntcfs; i++) {
            signalRead = fscanf(tcf_fp, "%d ", &(_NUCLEAR_TCF_->list_mode[i]));
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] nuclear_parser(): Cannot read the mode for nuclear TCF %d.\n",i);
                if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            if((_NUCLEAR_TCF_->list_mode[i] < 0) || (_NUCLEAR_TCF_->list_mode[i] >= _NUCLEAR_SETUP_->nN)) {
                if(flag_print) printf("[ERROR] nuclear_parser(): The mode for nuclear TCF %d is out of range.\n",i);
                if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        }
        if(flag_print) {
            if(flag_print) printf("Mode_list\n");
            for(int i = 0; i < _NUCLEAR_TCF_->ntcfs; i++) {
                if(flag_print) printf("%d ", _NUCLEAR_TCF_->list_mode[i]);
            } printf("\n");
        }

    } else {
        if(flag_print) printf("[ERROR] nuclear_parser(): The type of mode is not recognized.\n");
        if(flag_print) printf("[ERROR] nuclear_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    return;

}

void host_nuclear_tcf_deallocator(
    void* tcf
) {
    _SAFE_FREE(_NUCLEAR_TCF_->list_category);
    _SAFE_FREE(_NUCLEAR_TCF_->list_mode);
    free(tcf); tcf = NULL;
    return;
}

void host_nuclear_tcf_broadcaster(
    void* tcf_src,
    void* tcf_dst
) {
    // Nothing is done.
    return;

}
