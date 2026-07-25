/**
 * @file host_template_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Definiton of host functions of template system (or other self-defined systems)
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/system/template_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _TEMPLATE_SYSTEM_ ((struct template_system*)system)
#define _TEMPLATE_SETUP_ ((struct setup_definition*)setup)

void* host_template_system_allocator() {
    void* system;
    _SAFE_MALLOC_HOST_(system,void,1,sizeof(struct template_system));
    return system;
}

void host_template_system_parser(
    char* system_file,
    void* setup,
    void* system,
    int flag_print
) {

    if(flag_print) printf("---------- System phase template ----------\n");

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // define the system size
    _TEMPLATE_SETUP_->systemSize = sizeof(struct template_system);

    fp = fopen(system_file, "r");
    if (fp == NULL) {
        if(flag_print) printf("[ERROR] template_parser(): cannot open the system file\n");
        if(flag_print) printf("[ERROR] template_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    /* From this we modify ... */
    signalRead = fscanf(fp, "Scattering_model_type = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] template_parser(): cannot read the template model type with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] template_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Scattering_model_type                      %s\n",buffer);
    
    /* Yes, as an example! */

    _TEMPLATE_SETUP_->nF = 2;
    if(flag_print) printf("Number_of_electronic_states                %d\n",_TEMPLATE_SETUP_->nF);
    _TEMPLATE_SYSTEM_->nF = _TEMPLATE_SETUP_->nF;
    
    _TEMPLATE_SETUP_->nN = 1;
    if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_TEMPLATE_SETUP_->nN);
    _TEMPLATE_SYSTEM_->nN = _TEMPLATE_SETUP_->nN;

    _SAFE_MALLOC_HOST_(_TEMPLATE_SYSTEM_->nuclearMass,double,_TEMPLATE_SETUP_->nN,sizeof(double));
    if(flag_print) printf("RepresentationSystem                       DIABATIC\n");

    for(int nk = 0; nk < _TEMPLATE_SETUP_->nN; nk++)
        _TEMPLATE_SYSTEM_->nuclearMass[nk] = 2000.0;
    if(flag_print) printf("Mass                                       ALL_2000.0\n");

    _TEMPLATE_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;

    // * This is just used to choose...
    // _TEMPLATE_SYSTEM_->template_force_field = _DEVICE_FUNCTION(device_template_system_force_field_SAC);

    fclose(fp);
    return;
}

void host_template_system_deallocator(
    void* system
) {
    _SAFE_FREE(_TEMPLATE_SYSTEM_->nuclearMass);
    free(_TEMPLATE_SYSTEM_); system = NULL;
    return;
}

void host_template_system_broadcaster(
    void* system_src,
    void* system_dst
) {
    // Nothing is done as in the cache mode on the common heterogeneous platformss there is no operation required on host.
    return;
}

double* host_template_system_frequency(void* system) {
    // No frequency is defined
    return NULL;
}

double* host_template_system_beta(void* system) {
    // No beta is defined
    return NULL;
}

double* host_template_system_mass(void* system) {
    return _TEMPLATE_SYSTEM_->nuclearMass;
}
