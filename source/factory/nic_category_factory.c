/**
 * @file nic_category_factory.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Selects the nic category and related functions
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @note
 *  The file is defined in setup_parser.h and should
 *      in principle include all the nic functions
 *      in principle include all the system functions
 */

#include "../../include/util/util_setup.h"
#include "../../include/util/util_setup_parser.h"
#include "../../include/nic.h"

int nuclearInitialConditionCategory_factory(char* buffer, struct setup_definition* setup) {
    
    if(strncmp("equilibrium_wigner", buffer, 18) == 0) {
        
        /**
         * @brief Index 1: Equilibrium Wigner distribution for harmonic oscillators (equilibrium_wigner)
         * @details This category includes the equilibrium Wigner distribution for harmonic oscillators. See `host_equilibrium_wigner_nic_parser()` for more details.
         * 
         */

        setup->host_nicAllocator = host_equilibrium_wigner_nic_allocator;
        setup->host_nicParser = host_equilibrium_wigner_nic_parser;
        setup->host_nicDeallocator = host_equilibrium_wigner_nic_deallocator;
        setup->host_nicBroadcaster = host_equilibrium_wigner_nic_broadcaster;
        setup->device_nicAllocator = _DEVICE_FUNCTION(device_equilibrium_wigner_nic_allocator);
        setup->device_nicBroadcaster = _DEVICE_FUNCTION(device_equilibrium_wigner_nic_broadcaster);
        setup->device_nicDeallocator = _DEVICE_FUNCTION(device_equilibrium_wigner_nic_deallocator);
        setup->device_nicInitializer = _DEVICE_FUNCTION(device_equilibrium_wigner_nic_initializer);
        
        return 1;
    
    } else if(strncmp("ground_state_wigner", buffer, 20) == 0) {
        
        /**
         * @brief Index 2: Ground state Wigner distribution for harmonic oscillators (ground_state_wigner)
         * @details This category includes the ground state Wigner distribution for harmonic oscillators. See `host_ground_state_wigner_nic_parser()` for more details.
         * 
         */
        
        setup->host_nicAllocator = host_ground_state_wigner_nic_allocator;
        setup->host_nicParser = host_ground_state_wigner_nic_parser;
        setup->host_nicDeallocator = host_ground_state_wigner_nic_deallocator;
        setup->host_nicBroadcaster = host_ground_state_wigner_nic_broadcaster;
        setup->device_nicAllocator = _DEVICE_FUNCTION(device_ground_state_wigner_nic_allocator);
        setup->device_nicBroadcaster = _DEVICE_FUNCTION(device_ground_state_wigner_nic_broadcaster);
        setup->device_nicDeallocator = _DEVICE_FUNCTION(device_ground_state_wigner_nic_deallocator);
        setup->device_nicInitializer = _DEVICE_FUNCTION(device_ground_state_wigner_nic_initializer);

        return 2;

    } else if(strncmp("equilibrium_classical", buffer, 22) == 0) {
        
        /**
         * @brief Index 3: Classical equilibrium distribution for harmonic oscillators (equilibrium_classical)
         * @details This category includes the classical equilibrium distribution for harmonic oscillators. See `host_equilibrium_classical_nic_parser()` for more details.
         * 
         */

        setup->host_nicAllocator = host_equilibrium_classical_nic_allocator;
        setup->host_nicParser = host_equilibrium_classical_nic_parser;
        setup->host_nicDeallocator = host_equilibrium_classical_nic_deallocator;
        setup->host_nicBroadcaster = host_equilibrium_classical_nic_broadcaster;
        setup->device_nicAllocator = _DEVICE_FUNCTION(device_equilibrium_classical_nic_allocator);
        setup->device_nicBroadcaster = _DEVICE_FUNCTION(device_equilibrium_classical_nic_broadcaster);
        setup->device_nicDeallocator = _DEVICE_FUNCTION(device_equilibrium_classical_nic_deallocator);
        setup->device_nicInitializer = _DEVICE_FUNCTION(device_equilibrium_classical_nic_initializer);

        return 3;

    } else if(strncmp("single_point", buffer, 13) == 0) {
        
        /**
         * @brief Index 4: All nuclei initially at a single point (single_point)
         * @details This category includes the case where all nuclei are initially at a single point. See `host_single_point_nic_parser()` for more details.
         * 
         */

        setup->host_nicAllocator = host_single_point_nic_allocator;
        setup->host_nicParser = host_single_point_nic_parser;
        setup->host_nicDeallocator = host_single_point_nic_deallocator;
        setup->host_nicBroadcaster = host_single_point_nic_broadcaster;
        setup->device_nicAllocator = _DEVICE_FUNCTION(device_single_point_nic_allocator);
        setup->device_nicBroadcaster = _DEVICE_FUNCTION(device_single_point_nic_broadcaster);
        setup->device_nicDeallocator = _DEVICE_FUNCTION(device_single_point_nic_deallocator);
        setup->device_nicInitializer = _DEVICE_FUNCTION(device_single_point_nic_initializer);

        return 4;

    } else if(strncmp("from_file", buffer, 10) == 0) {
        
        /**
         * @brief Index 5: All nuclei initially at different points read from a file (from_file)
         * @details This category includes the case where all nuclei are initially at different points read from a file. See `host_from_file_nic_parser()` for more details.
         * 
         */

        setup->host_nicAllocator = host_from_file_nic_allocator;
        setup->host_nicParser = host_from_file_nic_parser;
        setup->host_nicDeallocator = host_from_file_nic_deallocator;
        setup->host_nicBroadcaster = host_from_file_nic_broadcaster;
        setup->device_nicAllocator = _DEVICE_FUNCTION(device_from_file_nic_allocator);
        setup->device_nicBroadcaster = _DEVICE_FUNCTION(device_from_file_nic_broadcaster);
        setup->device_nicDeallocator = _DEVICE_FUNCTION(device_from_file_nic_deallocator);
        setup->device_nicInitializer = _DEVICE_FUNCTION(device_from_file_nic_initializer);

        return 5;

    } else {

        /**
         * @brief Index -1: Not recognized
         * @details The input string does not match any supported nuclear initial condition category, and the program will be terminated by `setup_parser()` after this function returns -1.
         * 
         */

        return -1;
    }
}