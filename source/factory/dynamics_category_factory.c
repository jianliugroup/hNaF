/**
 * @file dynamics_category_factory.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the factory function for the dynamics category
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * @details
 *  The file is defined in setup_parser.h and should
 *      in principle include all the dynamics functions
 */

#include "../../include/util/util_setup.h"
#include "../../include/util/util_setup_parser.h"
#include "../../include/dynamics.h"

int dynamicsCategory_factory(char* buffer, struct setup_definition* setup) {

    // The following branches will be released.

    if(strncmp("mean_field", buffer, 11) == 0) {\

        /**
         * @brief Index 1: Mean-field dynamics (mean_field)
         * @details This category includes the mean-field dynamics in which the nuclear force is determined by all density matrix elements. See `host_mean_field_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_mean_field_dynamics_allocator;
        setup->host_dynamicsParser = host_mean_field_dynamics_parser;
        setup->host_dynamicsDeallocator = host_mean_field_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_mean_field_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_mean_field_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_mean_field_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_mean_field_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_mean_field_dynamics_run);

        return 1;

    } else if(strncmp("mean_field_cv", buffer, 14) == 0) {
        
        /**
         * @brief Index 2: Mean-field cv (with commutator variables) dynamics (mean_field_cv)
         * @details This category includes the mean-field dynamics with commutator variables, in which the nuclear force is determined by all density matrix elements estimated with both electronic coordinates and commutator variables. See `host_mean_field_cv_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_mean_field_cv_dynamics_allocator;
        setup->host_dynamicsParser = host_mean_field_cv_dynamics_parser;
        setup->host_dynamicsDeallocator = host_mean_field_cv_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_mean_field_cv_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_mean_field_cv_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_mean_field_cv_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_mean_field_cv_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_mean_field_cv_dynamics_run);

        return 2;

    } else if (strncmp("naf", buffer, 4) == 0) {

        /**
         * @brief Index 3: NaF (nonadiabatic field) dynamics (naf)
         * @details This category includes the nonadiabatic field (NaF) dynamics with both adiabatic nuclear force determined from the maximum-populated state and nonadiabatic force contributed from electronic coherence. See `host_naf_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_naf_dynamics_allocator;
        setup->host_dynamicsParser = host_naf_dynamics_parser;
        setup->host_dynamicsDeallocator = host_naf_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_naf_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_naf_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_naf_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_naf_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_naf_dynamics_run);

        return 3;

    } else if(strncmp("nafcv", buffer, 6) == 0) {
        
        /**
         * @brief Index 4: NaF-cv (nonadiabatic field with commutator variables) dynamics (nafcv)
         * @details This category includes the nonadiabatic field (NaF) dynamics with commutator variables, in which the nuclear force is determined by the maximum-populated state and nonadiabatic force contributed from electronic coherence. In calculation of the nuclear force, the estimation of electronic density matrix depends on both electronic coordinates and commutator variables. See `host_nafcv_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_nafcv_dynamics_allocator;
        setup->host_dynamicsParser = host_nafcv_dynamics_parser;
        setup->host_dynamicsDeallocator = host_nafcv_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_nafcv_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_nafcv_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_nafcv_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_nafcv_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_nafcv_dynamics_run);

        return 4;

    } else if(strncmp("naftw",buffer,6) == 0) {
        
        /**
         * @brief Index 5: NaF-TW (nonadiabatic field with triangle window function) dynamics (naftw)
         * @details This category includes the nonadiabatic field (NaF) dynamics with triangle window function, in which the nuclear force is determined by the maximum-populated state and nonadiabatic force contributed from electronic coherence. In calculation of the nuclear force, the estimation of electronic density matrix depends on electronic coordinates and is modified to adapt the triangle window function. See `host_naftw_dynamics_parser()` for more details.
         */

        setup->host_dynamicsAllocator = host_naftw_dynamics_allocator;
        setup->host_dynamicsParser = host_naftw_dynamics_parser;
        setup->host_dynamicsDeallocator = host_naftw_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_naftw_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_naftw_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_naftw_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_naftw_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_naftw_dynamics_run);

        return 5;

    }  else if (strncmp("fssh", buffer, 5) == 0) {

        /**
         * @brief Index 6: FSSH (Tully's fewest-switches surface hopping) dynamics (fssh)
         * @details This category includes the Tully's fewest-switches surface hopping (FSSH) dynamics, in which the nuclear force is determined by the current active state and nonadiabatic transitions are allowed between different electronic states according to Tully's stochastic fewest-switches algorithm. See `host_fssh_dynamics_parser()` for more details.
         */

        setup->host_dynamicsAllocator = host_fssh_dynamics_allocator;
        setup->host_dynamicsParser = host_fssh_dynamics_parser;
        setup->host_dynamicsDeallocator = host_fssh_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_fssh_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_fssh_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_fssh_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_fssh_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_fssh_dynamics_run);

        return 6;

    }
    
    // ! The following branches serves as just completions
    // !  and is provided for reference and data repeating only.
    // ! We do not recommend using these branches in real applications.
    // ! For those branches that have been already published in our articles,
    // !  we guarantee the code correctness with a strict quality control.
    // ! The index will begin with 101.
    // ! We strongly do not recommend using the unmentioned dynamics
    // !  as they are of test branch.
    // ! The index will begin with 201.

    else if (strncmp("mash", buffer, 5) == 0) {

        /**
         * @brief Index 101: MASH (mapping approach to surface hopping) dynamics (mash)
         * @details This category includes the mapping approach to surface hopping (MASH) dynamics, in which the nuclear force is determined by the current active state and nonadiabatic transitions are allowed between different electronic states according to the MASH algorithm. See `host_mash_dynamics_parser()` for more details.
         * We note that the original MASH dynamics we tested, proposed by Mannouch and Richardson, is only defined for two-state systems and cannot deal with systems with more than two states due to their time-correlation functions. However, the dynamics itself can be extended to multi-state systems.
         * 
         */

        setup->host_dynamicsAllocator = host_mash_dynamics_allocator;
        setup->host_dynamicsParser = host_mash_dynamics_parser;
        setup->host_dynamicsDeallocator = host_mash_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_mash_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_mash_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_mash_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_mash_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_mash_dynamics_run);

        return 101;

    } else if (strncmp("msmash", buffer, 7) == 0) {
        
        /**
         * @brief Index 102: MS-MASH (multistate mapping approach to surface hopping) dynamics (msmash)
         * @details This category includes the multistate mapping approach to surface hopping (MS-MASH) dynamics, in which the nuclear force is determined by the current active state and nonadiabatic transitions are allowed between different electronic states according to the MS-MASH algorithm. See `host_msmash_dynamics_parser()` for more details.
         * We note that the MS-MASH dynamics proposed by Runeson and Manolopoulos behaves differently from the original MASH dynamics proposed by Mannouch and Richardson.
         * 
         */

        setup->host_dynamicsAllocator = host_msmash_dynamics_allocator;
        setup->host_dynamicsParser = host_msmash_dynamics_parser;
        setup->host_dynamicsDeallocator = host_msmash_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_msmash_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_msmash_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_msmash_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_msmash_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_msmash_dynamics_run);
        
        return 102;

    } else if (strncmp("naffssh", buffer, 8) == 0) {

        /**
         * @brief Index 103: NaF-FSSH (nonadiabatic field with Tully's fewest-switches surface hopping) dynamics (naffssh)
         * @details This category includes the nonadiabatic field (NaF) dynamics with Tully's fewest-switches surface hopping (FSSH), in which the active state of NaF is determined by Tully's stochastic fewest-switches algorithm. See `host_naffssh_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_naffssh_dynamics_allocator;
        setup->host_dynamicsParser = host_naffssh_dynamics_parser;
        setup->host_dynamicsDeallocator = host_naffssh_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_naffssh_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_naffssh_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_naffssh_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_naffssh_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_naffssh_dynamics_run);

        return 103;

    } else if (strncmp("pcsh", buffer, 5) == 0) {

        /**
         * @brief Index 201: PCSH (phase-corrected surface hopping) dynamics (pcsh)
         * @details This category includes the phase-corrected surface hopping (PCSH) dynamics, in which the evolution of electronic DOFs are modified by a phase-correction while the dynamics maintains the structure of FSSH. See `host_pcsh_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_pcsh_dynamics_allocator;
        setup->host_dynamicsParser = host_pcsh_dynamics_parser;
        setup->host_dynamicsDeallocator = host_pcsh_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_pcsh_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_pcsh_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_pcsh_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_pcsh_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_pcsh_dynamics_run);

        return 201;

    } else if (strncmp("nafpcsh", buffer, 8) == 0) {

        /**
         * @brief Index 202: NaF-PCSH (nonadiabatic field with phase-corrected surface hopping) dynamics (nafpcsh)
         * @details This category includes the nonadiabatic field (NaF) dynamics with phase-corrected surface hopping (PCSH), in which the active state of NaF is determined by a stochastic surface hopping and the evolution of electronic DOF is modified by phase-correction. See `host_nafpcsh_dynamics_parser()` for more details.
         * Also note that this is an unstable dynamics.
         * 
         */

        setup->host_dynamicsAllocator = host_nafpcsh_dynamics_allocator;
        setup->host_dynamicsParser = host_nafpcsh_dynamics_parser;
        setup->host_dynamicsDeallocator = host_nafpcsh_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_nafpcsh_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_nafpcsh_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_nafpcsh_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_nafpcsh_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_nafpcsh_dynamics_run);

        return 202;

    } else if (strncmp("mpcsh", buffer, 6) == 0) {

        /**
         * @brief Index 203: mPCSH (modified phase-corrected surface hopping) dynamics (mpcsh)
         * @details This category includes the modified phase-corrected surface hopping (mPCSH) dynamics, in which the evolution of electronic DOFs is modified by a decohered phase-correction while the dynamics maintains the structure of FSSH. See `host_mpcsh_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_mpcsh_dynamics_allocator;
        setup->host_dynamicsParser = host_mpcsh_dynamics_parser;
        setup->host_dynamicsDeallocator = host_mpcsh_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_mpcsh_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_mpcsh_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_mpcsh_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_mpcsh_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_mpcsh_dynamics_run);
        printf("[ERROR] The mPCSH algorithm is not examined. The last version shows wrong behaviour.\n");
        printf("[ERROR] Exit with return -1.\n");
        exit(-1);

        return 203;

    } else if (strncmp("bcsh", buffer, 5) == 0) {

        /**
         * @brief Index 204: Branching-corrected surface hopping (BCSH) dynamics (bcsh)
         * @details This category includes the branching-corrected surface hopping (BCSH) dynamics, in which the nuclear force is determined by the current active state and nonadiabatic transitions are allowed between different electronic states according to a branching-corrected algorithm. See `host_bcsh_dynamics_parser()` for more details.
         * 
         */

        setup->host_dynamicsAllocator = host_bcsh_dynamics_allocator;
        setup->host_dynamicsParser = host_bcsh_dynamics_parser;
        setup->host_dynamicsDeallocator = host_bcsh_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_bcsh_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_bcsh_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_bcsh_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_bcsh_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_bcsh_dynamics_run);

        return 204;

    } else if (strncmp("nafbcsh", buffer, 8) == 0) {

        /**
         * @brief Index 205: NaF-BCSH (nonadiabatic field with branching-corrected surface hopping) dynamics (nafbcsh)
         * @details This category includes the nonadiabatic field (NaF) dynamics with branching-corrected surface hopping (BCSH), in which the active state of NaF is determined by a branching-corrected surface hopping algorithm. See `host_nafbcsh_dynamics_parser()` for more details.
         * Note that this is an unstable dynamics.
         * 
         */

        setup->host_dynamicsAllocator = host_nafbcsh_dynamics_allocator;
        setup->host_dynamicsParser = host_nafbcsh_dynamics_parser;
        setup->host_dynamicsDeallocator = host_nafbcsh_dynamics_deallocator;
        setup->host_dynamicsBroadcaster = host_nafbcsh_dynamics_broadcaster;
        setup->device_dynamicsAllocator = _DEVICE_FUNCTION(device_nafbcsh_dynamics_allocator);
        setup->device_dynamicsBroadcaster = _DEVICE_FUNCTION(device_nafbcsh_dynamics_broadcaster);
        setup->device_dynamicsDeallocator = _DEVICE_FUNCTION(device_nafbcsh_dynamics_deallocator);
        setup->device_dynamicsRun = _DEVICE_FUNCTION(device_nafbcsh_dynamics_run);

        return 205;

    } else {

        /**
         * @brief Index -1: Not recognized
         * @details The input string does not match any supported dynamics category, and the program will be terminated by `setup_parser()` after this function returns -1.
         */

        return -1;
    }
    
}