/**
 * @file eic_category_factory.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the factory function for the eic category
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @note 
 *  The file is defined in setup_parser.h and should
 *      in principle include all the eic functions
 * 
 */

#include "../../include/util/util_setup.h"
#include "../../include/util/util_setup_parser.h"
#include "../../include/eic.h"


int electronicInitialConditionCategory_factory(char* buffer, struct setup_definition* setup) {

    if(strncmp("spherical", buffer, 10) == 0) {

        /**
         * @brief Index 1: Spherical initial condition (spherical)
         * @details This category includes a uniform distribution on the constraint coordinate-momentum phase space of electronic DOFs. See `host_spherical_eic_parser()` for more details.
         *  
         */

        setup->host_eicAllocator = host_spherical_eic_allocator;
        setup->host_eicParser = host_spherical_eic_parser;
        setup->host_eicDeallocator = host_spherical_eic_deallocator;
        setup->host_eicBroadcaster = host_spherical_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_spherical_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_spherical_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_spherical_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_spherical_eic_initializer);
        
        return 1;
        
    } else if (strncmp("stiefel", buffer, 8) == 0) {

        /**
         * @brief Index 2: Stiefel initial condition (stiefel)
         * @details This category includes an initial condition corresponding to the spherical initial condition based on the Stiefel manifold of the coordinate-momentum phase space of electronic DOFs. Commutator variables are initialized, while the rest is just as the spherical case. See `host_stiefel_eic_parser()` for more details.
         * 
         */
        
         setup->host_eicAllocator = host_stiefel_eic_allocator;
        setup->host_eicParser = host_stiefel_eic_parser;
        setup->host_eicDeallocator = host_stiefel_eic_deallocator;
        setup->host_eicBroadcaster = host_stiefel_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_stiefel_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_stiefel_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_stiefel_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_stiefel_eic_initializer);

        return 2;

    } else if (strncmp("single_point", buffer, 13) == 0) {

        /**
         * @brief Index 3: Single point initial condition (single_point)
         * @details This category includes a sampling with a single point initial condition of electronic DOFs, shared by all trajectories. See `host_single_point_eic_parser()` for more details.
         * 
         */

        setup->host_eicAllocator = host_single_point_eic_allocator;
        setup->host_eicParser = host_single_point_eic_parser;
        setup->host_eicDeallocator = host_single_point_eic_deallocator;
        setup->host_eicBroadcaster = host_single_point_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_single_point_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_single_point_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_single_point_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_single_point_eic_initializer);
        
        return 3;
          
    } else if (strncmp("uniform_domination", buffer, 19) == 0) {

        /**
         * @brief Index 4: Sampling uniformly on the dominated region of a given state (uniform_domination)
         * @details This category includes an initial condition uniformly sampled on the region where a given electronic state has a maximum population on the constraint coordinate-momentum phase space of electronic DOFs. Commutator variables are initialized as well. See `host_uniform_domination_eic_parser()` for more details.
         * 
         */

        setup->host_eicAllocator = host_uniform_domination_eic_allocator;
        setup->host_eicParser = host_uniform_domination_eic_parser;
        setup->host_eicDeallocator = host_uniform_domination_eic_deallocator;
        setup->host_eicBroadcaster = host_uniform_domination_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_uniform_domination_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_uniform_domination_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_uniform_domination_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_uniform_domination_eic_initializer);

        return 4;
        
    } else if (strncmp("triangle_window",buffer,16) == 0) {

        /**
         * @brief Index 5: Sampling on a triangle window (triangle_window)
         * @details This category includes an initial condition sampled on a triangle window in the constraint coordinate-momentum phase space of electronic DOFs. Commutator variables are defined in this initialization. See `host_triangle_window_eic_parser()` for more details.
         * 
         */

        setup->host_eicAllocator = host_triangle_window_eic_allocator;
        setup->host_eicParser = host_triangle_window_eic_parser;
        setup->host_eicDeallocator = host_triangle_window_eic_deallocator;
        setup->host_eicBroadcaster = host_triangle_window_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_triangle_window_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_triangle_window_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_triangle_window_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_triangle_window_eic_initializer);
        
        return 5;
        
    } else if (strncmp("uniform_domination_rescaled", buffer, 28) == 0) {

        /**
         * @brief Index 6: Sampling uniformly on the dominated region of a given state with a rescaled radius (uniform_domination_rescaled)
         * @details This category includes an initial condition uniformly sampled on the region where a given electronic state has a maximum population on the constraint coordinate-momentum phase space of electronic DOFs. The radius of the constraint phase space is rescaled.  Commutator variables are initialized as well. See `host_uniform_domination_rescaled_eic_parser()` for more details.
         */

        setup->host_eicAllocator = host_uniform_domination_rescaled_eic_allocator;
        setup->host_eicParser = host_uniform_domination_rescaled_eic_parser;
        setup->host_eicDeallocator = host_uniform_domination_rescaled_eic_deallocator;
        setup->host_eicBroadcaster = host_uniform_domination_rescaled_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_uniform_domination_rescaled_eic_initializer);

        return 6;
        
    } else if (strncmp("from_file", buffer, 10) == 0) {

        /**
         * @brief Index 7: Sampling from a user-defined file (from_file)
         * @details This category includes an initial condition defined in a user-provided file. See `host_from_file_eic_parser()` for more details.
         */

        setup->host_eicAllocator = host_from_file_eic_allocator;
        setup->host_eicParser = host_from_file_eic_parser;
        setup->host_eicDeallocator = host_from_file_eic_deallocator;
        setup->host_eicBroadcaster = host_from_file_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_from_file_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_from_file_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_from_file_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_from_file_eic_initializer);

        return 7;
        
    } else if (strncmp("triangle_window_offonly",buffer,24) == 0) {

        /**
         * @brief Index 8: Sampling on a triangle window with only off-diagonal elements (triangle_window_offonly)
         * @details This category includes an initial condition sampled on a triangle window in the constraint coordinate-momentum phase space of electronic DOFs. Commutator variables are defined in this initialization. See `host_triangle_window_offonly_eic_parser()` for more details.
         * 
         */

        setup->host_eicAllocator = host_triangle_window_offonly_eic_allocator;
        setup->host_eicParser = host_triangle_window_offonly_eic_parser;
        setup->host_eicDeallocator = host_triangle_window_offonly_eic_deallocator;
        setup->host_eicBroadcaster = host_triangle_window_offonly_eic_broadcaster;
        setup->device_eicAllocator = _DEVICE_FUNCTION(device_triangle_window_offonly_eic_allocator);
        setup->device_eicBroadcaster = _DEVICE_FUNCTION(device_triangle_window_offonly_eic_broadcaster);
        setup->device_eicDeallocator = _DEVICE_FUNCTION(device_triangle_window_offonly_eic_deallocator);
        setup->device_eicInitializer = _DEVICE_FUNCTION(device_triangle_window_offonly_eic_initializer);
        
        return 8;
        
    } else {

        /**
         * @brief Index -1: Not recognized
         * @details The input string does not match any supported electronic initial condition category, and the program will be terminated by `setup_parser()` after this function returns -1.
         * 
         */
        
        return -1;
    }
}