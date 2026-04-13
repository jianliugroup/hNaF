/**
 * @file tcf_category_factory.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Selects the tcf category and related functions
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @note
 *  The file is defined in setup_parser.h and should
 *      in principle include all the tcf functions
 */

#include "../../include/util/util_setup.h"
#include "../../include/util/util_setup_parser.h"
#include "../../include/tcf.h"

int correlationFunctionCategory_factory(char* buffer, struct setup_definition* setup, int iTCF) {
    
    if(strncmp("meyer_miller", buffer, 13) == 0) {
        
        /**
         * @brief Index 1: Meyer-Miller correlation function (meyer_miller)
         * @details This category includes the Meyer-Miller correlation function, or the correlation function on the constraint phase space of electronic DOFs. The correlation function operates on electronic DOFs. See `host_meyer_miller_tcf_parser()` for more details.
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_meyer_miller_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_meyer_miller_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_meyer_miller_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_meyer_miller_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_meyer_miller_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_meyer_miller_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_meyer_miller_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_meyer_miller_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_meyer_miller_tcf_initializer);

        return 1;

    } else if(strncmp("nuclear", buffer, 8) == 0) {

        /**
         * @brief Index 2: Nuclear correlation function (nuclear)
         * @details This category includes the correlation function involving positive-integer powers of nuclear coordinates and momentum. The correlation function operates on nuclear DOFs. See `host_nuclear_tcf_parser()` for more details.
         * 
         */
        
         setup->host_tcfAllocator[iTCF] = host_nuclear_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_nuclear_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_nuclear_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_nuclear_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_nuclear_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_nuclear_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_nuclear_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_nuclear_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_nuclear_tcf_initializer);

        return 2;

    } else if(strncmp("ehrenfest",buffer,10) == 0) {

        /**
         * @brief Index 3. The correlation function used on Ehrenfest dynamics (ehrenfest)
         * @details This category includes the correlation function used on Ehrenfest dynamics. The correlation function operates on electronic DOFs. See `host_ehrenfest_tcf_parser()` for more details.
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_ehrenfest_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_ehrenfest_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_ehrenfest_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_ehrenfest_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_tcf_initializer);
        
        return 3;

    } else if(strncmp("ehrenfest_count",buffer,16) == 0) {

        /**
         * @brief Index 4: Ehrenfest correlation function with diagonal elements estimated by counting active states (ehrenfest_count)
         * @details This category includes the correlation function used on Ehrenfest dynamics, with the diagonal elements estimated by counting active states. The correlation function operates on electronic DOFs. See `host_ehrenfest_count_tcf_parser()` for more details.
         * Note that this correlation function is only valid with dynamics with active states, e.g., NaF and surface hopping.
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_ehrenfest_count_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_ehrenfest_count_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_ehrenfest_count_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_ehrenfest_count_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_count_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_count_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_count_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_count_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_ehrenfest_count_tcf_initializer);
        return 4;

    } else if(strncmp("mannouch_richardson",buffer,20) == 0) {

        /**
         * @brief Index 5: The Mannouch-Richardson correlation function for MASH (mannouch_richardson)
         * @details This category includes the correlation function used on MASH dynamics. The correlation function operates on electronic DOFs. See `host_mannouch_richardson_tcf_parser()` for more details.
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_mannouch_richardson_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_mannouch_richardson_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_mannouch_richardson_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_mannouch_richardson_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_tcf_initializer);
        
        return 5;

    } else if(strncmp("runeson_manolopoulos",buffer,21) == 0) {

        /**
         * @brief Index 6: The Runeson-Manolopoulos correlation function for MS-MASH (runeson_manolopoulos)
         * @details This category includes the correlation function used on MS-MASH dynamics. The correlation function operates on electronic DOFs. See `host_runeson_manolopoulos_tcf_parser()` for more details.
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_runeson_manolopoulos_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_runeson_manolopoulos_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_runeson_manolopoulos_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_runeson_manolopoulos_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_runeson_manolopoulos_tcf_initializer);
        
        return 6;
        
    } else if(strncmp("x2_window",buffer,10) == 0) {

        /**
         * @brief Index 7: The correlation function with x2-window (x2_window)
         * @details This category includes the correlation function labelled with cx2. The correlation function is defined on the phase space by introducing a window function of constant population on every on-diagonal correlation. See `host_x2_window_tcf_parser()` for more details.
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_x2_window_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_x2_window_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_x2_window_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_x2_window_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_x2_window_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_x2_window_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_x2_window_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_x2_window_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_x2_window_tcf_initializer);
        
        return 7;

    } else if(strncmp("triangle_window",buffer,16) == 0) {

        /**
         * @brief Index 8: The correlation function with triangle window function (triangle_window)
         * @details This category includes the correlation function with triangle window functions. See `host_triangle_window_tcf_parser()` for more details.
         */

        setup->host_tcfAllocator[iTCF] = host_triangle_window_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_triangle_window_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_triangle_window_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_triangle_window_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_triangle_window_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_triangle_window_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_triangle_window_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_triangle_window_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_triangle_window_tcf_initializer);
        
        return 8;
        
    } else if(strncmp("uniform_domination",buffer, 19) == 0) {

        /**
         * @brief Index 9: The correlation function with uniform domination (uniform_domination)
         * @details This category includes the correlation function with counting the maximum population on diagonal elements. See `host_uniform_domination_tcf_parser()` for more details.
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_uniform_domination_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_uniform_domination_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_uniform_domination_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_uniform_domination_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_uniform_domination_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_uniform_domination_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_uniform_domination_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_uniform_domination_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_uniform_domination_tcf_initializer);
        
        return 9;
        
    } else if(strncmp("nuclear_theta",buffer, 14) == 0) {

        /**
         * @brief Index 10: The correlation function with theta functions on nuclear DOFs (nuclear_theta)
         * @details This category includes the correlation function with theta functions on nuclear DOFs. Tensor products with correlation functions on electronic DOFs are also available. See `host_nuclear_theta_tcf_parser()` for more details.
         */

        setup->host_tcfAllocator[iTCF] = host_nuclear_theta_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_nuclear_theta_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_nuclear_theta_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_nuclear_theta_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_nuclear_theta_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_nuclear_theta_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_nuclear_theta_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_nuclear_theta_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_nuclear_theta_tcf_initializer);

        return 10;
        
    } else if(strncmp("mannouch_richardson_diabatic",buffer,29) == 0) {

        /**
         * @brief Index 11: The correlation function of MASH, but rotated into diabatic representation (mannouch_richardson_diabatic)
         * @details This category includes the correlation function used on MASH dynamics, but rotated into diabatic representation. The correlation function operates on electronic DOFs. See `host_mannouch_richardson_diabatic_tcf_parser()` for more details.
         * 
         */
        setup->host_tcfAllocator[iTCF] = host_mannouch_richardson_diabatic_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_mannouch_richardson_diabatic_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_mannouch_richardson_diabatic_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_mannouch_richardson_diabatic_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_mannouch_richardson_diabatic_tcf_initializer);

        return 11;

    } else if(strncmp("hill_window",buffer,12) == 0) {

        /**
         * @brief Index 12: The hill window correlation function (hill_window)
         * @details This category includes the correlation function with hill window functions. See `host_hill_window_tcf_parser()` for more details.
         * 
         * 
         */

        setup->host_tcfAllocator[iTCF] = host_hill_window_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_hill_window_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_hill_window_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_hill_window_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_hill_window_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_hill_window_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_hill_window_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_hill_window_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_hill_window_tcf_initializer);
        
        return 12;

    } else if(strncmp("triangle_window_offonly",buffer,24) == 0) {

        /**
         * @brief Index 13: The correlation function with triangle window function, off-diagonal K0 only (triangle_window_offonly)
         * @details This category includes the correlation function with triangle window functions with off-diagonal initial operator only. See `host_triangle_window_tcf_offonly_parser()` for more details.
         */

        setup->host_tcfAllocator[iTCF] = host_triangle_window_offonly_tcf_allocator;
        setup->host_tcfParser[iTCF] = host_triangle_window_offonly_tcf_parser;
        setup->host_tcfDeallocator[iTCF] = host_triangle_window_offonly_tcf_deallocator;
        setup->host_tcfBroadcaster[iTCF] = host_triangle_window_offonly_tcf_broadcaster;
        setup->device_tcfAllocator[iTCF] = _DEVICE_FUNCTION(device_triangle_window_offonly_tcf_allocator);
        setup->device_tcfBroadcaster[iTCF] = _DEVICE_FUNCTION(device_triangle_window_offonly_tcf_broadcaster);
        setup->device_tcfDeallocator[iTCF] = _DEVICE_FUNCTION(device_triangle_window_offonly_tcf_deallocator);
        setup->device_tcfTCF[iTCF] = _DEVICE_FUNCTION(device_triangle_window_offonly_tcf_tcf);
        setup->device_tcfInitializer[iTCF] = _DEVICE_FUNCTION(device_triangle_window_offonly_tcf_initializer);
        
        return 13;
        
    } else {
        
        /**
         * @brief Index -1: Not recognized
         * @details The input string does not match any supported correlation function category, and the program will be terminated by `setup_parser()` after this function returns -1.
         * 
         */

        return -1;
    }
}