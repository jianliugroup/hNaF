/**
 * @file device_setup_parser.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the necessary utils of setup on device
 * @version 0.1
 * 
 * @copyright Peking University 2024
 * @details
 *  The related .h is util_setup_parser.h
 */

#include "../../../include/util/util_setup_parser_device.h"
#include "../../../include/util/util_simple.h"

void device_setup_broadcaster(struct setup_definition* setup_src, struct setup_definition* setup_dst) {
    // WE DO NOT NEED TO ALLOCATE setup_dst as it is already allocated as we use a variable in the device kernel instead of a pointer.
    _SAFE_MALLOC_DEVICE_(setup_dst->correlationFunctionSize,int,setup_dst->nTCFs,sizeof(int));
    _SAFE_MALLOC_DEVICE_(setup_dst->listTCFSize,int,setup_dst->nTCFs,sizeof(int));
    _SAFE_MALLOC_DEVICE_(setup_dst->host_tcfAllocator,_Ty_host_tcfAllocator,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->host_tcfParser,_Ty_host_tcfParser,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->host_tcfDeallocator,_Ty_host_tcfDeallocator,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->host_tcfBroadcaster,_Ty_host_tcfBroadcaster,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->device_tcfAllocator,_Ty_device_tcfAllocator,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->device_tcfBroadcaster,_Ty_device_tcfBroadcaster,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->device_tcfDeallocator,_Ty_device_tcfDeallocator,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->device_tcfTCF,_Ty_device_tcfTCF,setup_dst->nTCFs,sizeof(void*));
    _SAFE_MALLOC_DEVICE_(setup_dst->device_tcfInitializer,_Ty_device_tcfInitializer,setup_dst->nTCFs,sizeof(void*));

    memcpy(setup_dst->correlationFunctionSize,setup_src->correlationFunctionSize,setup_dst->nTCFs*sizeof(int));
    memcpy(setup_dst->listTCFSize,setup_src->listTCFSize,setup_dst->nTCFs*sizeof(int));
    memcpy(setup_dst->host_tcfAllocator,setup_src->host_tcfAllocator,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->host_tcfParser,setup_src->host_tcfParser,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->host_tcfDeallocator,setup_src->host_tcfDeallocator,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->host_tcfBroadcaster,setup_src->host_tcfBroadcaster,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->device_tcfAllocator,setup_src->device_tcfAllocator,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->device_tcfBroadcaster,setup_src->device_tcfBroadcaster,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->device_tcfDeallocator,setup_src->device_tcfDeallocator,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->device_tcfTCF,setup_src->device_tcfTCF,setup_dst->nTCFs*sizeof(void*));
    memcpy(setup_dst->device_tcfInitializer,setup_src->device_tcfInitializer,setup_dst->nTCFs*sizeof(void*));

    return;
}

void device_setup_deallocator(struct setup_definition* setup) {

    _SAFE_FREE(setup->correlationFunctionSize);
    _SAFE_FREE(setup->listTCFSize);
    _SAFE_FREE(setup->host_tcfAllocator);
    _SAFE_FREE(setup->host_tcfParser);
    _SAFE_FREE(setup->host_tcfDeallocator);
    _SAFE_FREE(setup->host_tcfBroadcaster);
    _SAFE_FREE(setup->device_tcfAllocator);
    _SAFE_FREE(setup->device_tcfBroadcaster);
    _SAFE_FREE(setup->device_tcfDeallocator);
    _SAFE_FREE(setup->device_tcfTCF);
    _SAFE_FREE(setup->device_tcfInitializer);

    return;
}


