#ifndef _HNAF_DYNAMICS_H_
#define _HNAF_DYNAMICS_H_

/**
 * @file dynamics.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief contains all the dynamics headers
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include "math.h"

#include "numerical/numerical_random.h"

/**
 * @note The following headers are included in the release version.
 */

#include "dynamics/mean_field_dynamics.h"
#include "dynamics/mean_field_cv_dynamics.h"
#include "dynamics/naf_dynamics.h"
#include "dynamics/nafcv_dynamics.h"
#include "dynamics/naftw_dynamics.h"
#include "dynamics/fssh_dynamics.h"
#include "dynamics/mash_dynamics.h"
#include "dynamics/msmash_dynamics.h"
#include "dynamics/naffssh_dynamics.h"

/**
 * @note The following headers are not included in the release version.
 */

#include "dynamics/pcsh_dynamics.h"
#include "dynamics/nafpcsh_dynamics.h"
#include "dynamics/mpcsh_dynamics.h"
#include "dynamics/nafmpcsh_dynamics.h"
#include "dynamics/bcsh_dynamics.h"
#include "dynamics/nafbcsh_dynamics.h"

#endif // _HNAF_DYNAMICS_H_