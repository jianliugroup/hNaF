#ifndef _HNAF_UTIL_SETUP_PARSER_DEVICE_H_
#define _HNAF_UTIL_SETUP_PARSER_DEVICE_H_

/**
 * @file util_setup_parser.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief the setup utils on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "util_simple.h"
#include "util_setup.h"

/**
 * @brief Allocates and broadcasts the setup struct to dst from src. On device.
 * 
 * @param[in] setup_src         A typed pointer to the setup struct to be broadcasted
 * @param[out] setup_dst        A typed pointer to the setup struct to be allocated and to receive the broadcasted setup
 */
void device_setup_broadcaster(struct setup_definition* setup_src, struct setup_definition* setup_dst);

/**
 * @brief Deallocates the setup struct on device.
 * 
 * @param[in] setup             A typed pointer to the setup struct to be destructed
 */
void device_setup_deallocator(struct setup_definition* setup);

#endif // _HNAF_UTIL_SETUP_PARSER_DEVICE_H_