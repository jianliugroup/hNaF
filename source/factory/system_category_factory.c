/**
 * @file system_category_factory.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Selects the system category and related functions
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @note
 *  The file is defined in setup_parser.h and should
 *      in principle include all the system functions
 */

#include "../../include/util/util_setup.h"
#include "../../include/util/util_setup_parser.h"
#include "../../include/system.h"


int systemCategory_factory(char* buffer, struct setup_definition* setup) {
    
    if(strncmp("spin_boson", buffer, 10) == 0) {

        /**
         * @brief Index 1: Spin-boson models (spin_boson)
         * @details This category includes all nonadiabatic models with on-diagonal harmonic oscillators and linear couplings. Common examples include spin-boson models, linear vibronic coupling models, Holstein models and the site-exciton models. See `host_spin_boson_system_parser()` for more details.
         * 
         */

        setup->host_systemAllocator = host_spin_boson_system_allocator;
        setup->host_systemParser = host_spin_boson_system_parser;
        setup->host_systemDeallocator = host_spin_boson_system_deallocator;
        setup->host_systemBroadcaster = host_spin_boson_system_broadcaster;
        setup->host_systemFrequency = host_spin_boson_system_frequency;
        setup->host_systemBeta = host_spin_boson_system_beta;
        setup->host_systemMass = host_spin_boson_system_mass;
        setup->device_systemAllocator = _DEVICE_FUNCTION(device_spin_boson_system_allocator);
        setup->device_systemBroadcaster = _DEVICE_FUNCTION(device_spin_boson_system_broadcaster);
        setup->device_systemDeallocator = _DEVICE_FUNCTION(device_spin_boson_system_deallocator);
        setup->device_systemForceField = _DEVICE_FUNCTION(device_spin_boson_system_force_field);
        setup->device_systemFrequency = _DEVICE_FUNCTION(device_spin_boson_system_frequency);
        setup->device_systemBeta = _DEVICE_FUNCTION(device_spin_boson_system_beta);
        setup->device_systemMass = _DEVICE_FUNCTION(device_spin_boson_system_mass);
        
        return 1;

    } else if (strncmp("pure_electronic", buffer, 15) == 0) {

        /**
         * @brief Index 2: Pure electronic models (pure_electronic)
         * @details This category include models with only electronic degrees of freedom, but no nuclear degrees of freedom. See `host_pure_electronic_system_parser()` for more details.
         * 
         */

        setup->host_systemAllocator = host_pure_electronic_system_allocator;
        setup->host_systemParser = host_pure_electronic_system_parser;
        setup->host_systemDeallocator = host_pure_electronic_system_deallocator;
        setup->host_systemBroadcaster = host_pure_electronic_system_broadcaster;
        setup->host_systemFrequency = host_pure_electronic_system_frequency;
        setup->host_systemBeta = host_pure_electronic_system_beta;
        setup->host_systemMass = host_pure_electronic_system_mass;
        setup->device_systemAllocator = _DEVICE_FUNCTION(device_pure_electronic_system_allocator);
        setup->device_systemBroadcaster = _DEVICE_FUNCTION(device_pure_electronic_system_broadcaster);
        setup->device_systemDeallocator = _DEVICE_FUNCTION(device_pure_electronic_system_deallocator);
        setup->device_systemForceField = _DEVICE_FUNCTION(device_pure_electronic_system_force_field);
        setup->device_systemFrequency = _DEVICE_FUNCTION(device_pure_electronic_system_frequency);
        setup->device_systemBeta = _DEVICE_FUNCTION(device_pure_electronic_system_beta);
        setup->device_systemMass = _DEVICE_FUNCTION(device_pure_electronic_system_mass);

        return 2;
        
    } else if (strncmp("scattering", buffer, 10) == 0) {

        /**
         * @brief Index 3: Scattering models (scattering)
         * @details This category includes models for nonadiabatic scattering processes, which typically involve a few nuclear degrees of freedom and electronic states, where dissociation may happen. Currently Tully's three scattering models and Miller's 3-state Morse models are supported. See `host_scattering_system_parser()` for more details.
         * 
         */

        setup->host_systemAllocator = host_scattering_system_allocator;
        setup->host_systemParser = host_scattering_system_parser;
        setup->host_systemDeallocator = host_scattering_system_deallocator;
        setup->host_systemBroadcaster = host_scattering_system_broadcaster;
        setup->host_systemFrequency = host_scattering_system_frequency;
        setup->host_systemBeta = host_scattering_system_beta;
        setup->host_systemMass = host_scattering_system_mass;
        setup->device_systemAllocator = _DEVICE_FUNCTION(device_scattering_system_allocator);
        setup->device_systemBroadcaster = _DEVICE_FUNCTION(device_scattering_system_broadcaster);
        setup->device_systemDeallocator = _DEVICE_FUNCTION(device_scattering_system_deallocator);
        setup->device_systemForceField = _DEVICE_FUNCTION(device_scattering_system_force_field);
        setup->device_systemFrequency = _DEVICE_FUNCTION(device_scattering_system_frequency);
        setup->device_systemBeta = _DEVICE_FUNCTION(device_scattering_system_beta);
        setup->device_systemMass = _DEVICE_FUNCTION(device_scattering_system_mass);
        
        return 3;
        
    } else {

        /**
         * @brief Index -1: Not recognized
         * @details The input string does not match any supported system category, and the program will be terminated by `setup_parser()` after this function returns -1.
         * 
         */

        return -1;
    }
}
