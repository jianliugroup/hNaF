/**
 * @file host_scattering_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Definiton of host functions of scattering system (or other self-defined systems)
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "../../../../include/system/scattering_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _SCATTERING_SYSTEM_ ((struct scattering_system*)system)
#define _SCATTERING_SETUP_ ((struct setup_definition*)setup)

void* host_scattering_system_allocator() {
    void* system;
    _SAFE_MALLOC_HOST_(system,void,1,sizeof(struct scattering_system));
    return system;
}

void host_scattering_system_parser(
    char* system_file,
    void* setup,
    void* system,
    int flag_print
) {

    if(flag_print) printf("---------- System phase scattering ----------\n");

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // define the system size
    _SCATTERING_SETUP_->systemSize = sizeof(struct scattering_system);

    fp = fopen(system_file, "r");
    if (fp == NULL) {
        if(flag_print) printf("[ERROR] scattering_parser(): cannot open the system file\n");
        if(flag_print) printf("[ERROR] scattering_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "Scattering_model_type = %s\n", buffer);
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] scattering_parser(): cannot read the scattering model type with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] scattering_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Scattering_model_type                      %s\n",buffer);
    
    if(strncmp("Tully_SAC", buffer, 9) == 0) {

        _SCATTERING_SETUP_->nF = 2;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_SAC);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 2000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;
        
        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_2000.0\n");

    } else if(strncmp("Tully_DAC", buffer, 9) == 0) {

        _SCATTERING_SETUP_->nF = 2;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_DAC);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 2000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;
        
        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_2000.0\n");

    } else if(strncmp("Tully_ECR", buffer, 9) == 0) {

        _SCATTERING_SETUP_->nF = 2;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_ECR);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 2000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;
        
        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_2000.0\n");

    } else if(strncmp("Tully_ASYSAC", buffer, 12) == 0) {

        _SCATTERING_SETUP_->nF = 2;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_ASYSAC);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 1980.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;
        
        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_1980.0\n");

    } else if(strncmp("Morse3_1_norefl", buffer, 15) == 0) {
        
        _SCATTERING_SETUP_->nF = 3;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_1_norefl);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 20000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;

        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_20000.0\n");

    } else if(strncmp("Morse3_1_refl",buffer,13) == 0) {

        _SCATTERING_SETUP_->nF = 3;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_1_refl);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 20000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;

        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_20000.0\n");

    } else if(strncmp("Morse3_2_norefl", buffer, 15) == 0) {
        
        _SCATTERING_SETUP_->nF = 3;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_2_norefl);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 20000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;

        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_20000.0\n");

    } else if(strncmp("Morse3_2_refl", buffer, 15) == 0) {
        
        _SCATTERING_SETUP_->nF = 3;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_2_refl);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 20000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;

        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_20000.0\n");

    } else if(strncmp("Morse3_3_norefl", buffer, 15) == 0) {
        
        _SCATTERING_SETUP_->nF = 3;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_3_norefl);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 20000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;

        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_20000.0\n");

    } else if(strncmp("Morse3_3_refl", buffer, 15) == 0) {
        
        _SCATTERING_SETUP_->nF = 3;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_Morse3_3_refl);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 20000.0;

        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;

        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_20000.0\n");

    } else if (strncmp("Morse15cp", buffer, 10) == 0) {

        _SCATTERING_SETUP_->nF = 15;
        _SCATTERING_SETUP_->nN = 1;
        _SCATTERING_SYSTEM_->scattering_force_field = _DEVICE_FUNCTION(device_scattering_system_force_field_Morse15CP);
        _SCATTERING_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
        _SAFE_MALLOC_HOST_(_SCATTERING_SYSTEM_->nuclearMass,double,_SCATTERING_SETUP_->nN,sizeof(double));
        for(int nk = 0; nk < _SCATTERING_SETUP_->nN; nk++)
            _SCATTERING_SYSTEM_->nuclearMass[nk] = 2000.0;
        
        // Print and post-process
        if(flag_print) printf("Number_of_electronic_states                %d\n",_SCATTERING_SETUP_->nF);
        _SCATTERING_SYSTEM_->nF = _SCATTERING_SETUP_->nF;

        if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SCATTERING_SETUP_->nN);
        _SCATTERING_SYSTEM_->nN = _SCATTERING_SETUP_->nN;

        if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
        if(flag_print) printf("Mass                                       ALL_2000.0\n");

    } else {

        if(flag_print) printf("[ERROR] scattering_parser(): Cannot recognize the scattering model type %s.\n", buffer);
        if(flag_print) printf("[ERROR] scattering_parser(): Terminated with exit 1.\n");
        exit(1);
        
    }

    fclose(fp);
    return;
}

void host_scattering_system_deallocator(
    void* system
) {
    _SAFE_FREE(_SCATTERING_SYSTEM_->nuclearMass);
    free(_SCATTERING_SYSTEM_); system = NULL;
    return;
}

void host_scattering_system_broadcaster(
    void* system_src,
    void* system_dst
) {
    // Nothing is done as in the cache mode on the common heterogeneous platformss there is no operation required on host.
    return;
}

double* host_scattering_system_frequency(void* system) {
    // No frequency is defined
    return NULL;
}

double* host_scattering_system_beta(void* system) {
    // No beta is defined
    return NULL;
}

double* host_scattering_system_mass(void* system) {
    return _SCATTERING_SYSTEM_->nuclearMass;
}
