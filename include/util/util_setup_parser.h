#ifndef _HNAF_UTIL_SETUP_PARSER_H_
#define _HNAF_UTIL_SETUP_PARSER_H_

/**
 * @file util_setup_parser.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the setup parser and utils on host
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
 * @brief Parse the file to get setup parameters, and construct a setup.
 * 
 * @param[in] setup_file         A FILE* pointer to the setup file to parse
 * @param[out] setup             A typed pointer to the setup struct to be constructed
 * @param[out] nbatch            A typed pointer to an integer to store the number of batches to be set
 * @param[out] seed              A typed pointer to an integer to store the seed to be set
 * @param[in] flag_print         A flag for printing the parsed information
 * @param[in] MPI_rank           The rank of the current MPI process
 * @param[in] ndph               Number of devices per host
 * 
 * @details
 * This function parses a setup file to extract global settings and workflow, and constructs the setup struct. We recommend you to read Tutorial 03 for a quick start.
 * The function is defined in `source/parser/host/host_setup_parser.c`
 * The input setup_file is a text file in the following format:
```
Title = <string, title of the task>
Output = <string, the path of the output binary>
Number_of_initial_conditions_per_batch = <int, number of trajectories per device>
Number_of_batches = <int, number of hosts>
RNG_seed = <int, seed of RNG>
Total_time = <float, total time in atomic unit>
Time_step = <float, dynamical time step in atomic unit>
Number_of_steps_per_sample = <int, number of dynamical steps between two adjacant TCF samples>
System_category = <string, type of system>
Nuclear_initial_condition_category = <string, type of nuclear initial condition (nic)>
Dynamics_category = <string, type of dynamics>
Electronic_initial_condition_category = <string, type of electronic initial condition (eic)>
Number_of_TCFs = <int, number of TCFs to report>
Correlation_function_category_list
Correlation_function_category = <string, type of the 0th TCF to report>
Correlation_function_category = <string, type of the 1st TCF to report>
<...>
Correlation_function_category = <string, type of the last TCF to report>
```
 * The detailed description of each parameter is listed below,
 * - Title: A string characters describing the title of the tasks. The maximum length is controlled by the size of `char buffer[]`.
 * - Output: A string describing the path of the output binary file. The maximum length is controlled by the size of `char buffer[]`.
 * - Number_of_initial_conditions_per_batch: An integer describing the number of trajectories per device. The total number of trajectories is `Number_of_initial_conditions_per_batch * Number_of_batches * Number_of_devices_per_host`.
 * - Number_of_batches: An integer describing the number of hosts. The total number of trajectories is `Number_of_initial_conditions_per_batch * Number_of_batches * Number_of_devices_per_host`.
 * - RNG_seed: A positive integer describing the seed of the random number generator of the first layer on host. If the string is "random", the seed is generated from the current time. If the string is "fixed", the seed is set to a default value defined by `_DEFAULT_SEED`. Otherwise, it should be a positive integer. We recommend using an integer as our seed. *WARNING!* The seed should never be zero, or the randomness will be corrupted.
 * - Total_time: A float describing the total time of the dynamics in atomic unit.
 * - Time_step: A float describing the time step of the dynamics in atomic unit.
 * - Number_of_steps_per_sample: An integer of the number of dynamical steps between two adjacant TCF samples. For example, if the `Time_step` is 0.1 au with `Number_of_steps_per_sample` to be 10, then the TCF is sampled every 1.0 au.
 * - System_category: A string describing the type of system. See `systemCategory_factory()` for supported system categories.
 * - Nuclear_initial_condition_category: A string describing the type of nuclear initial condition (nic). See `nuclearInitialConditionCategory_factory()` for supported nic categories.
 * - Dynamics_category: A string describing the type of dynamics. See `dynamicsCategory_factory()` for supported dynamics categories.
 * - Electronic_initial_condition_category: A string describing the type of electronic initial condition (eic). See `electronicInitialConditionCategory_factory()` for supported eic categories.
 * - Number_of_TCFs: An integer of the number of TCFs to report. Should be a positive integer and should exactly match the number of lines with `Correlation_function_category = <string>` below.
 * - Correlation_function_category_list: A title line indicating the start of the list of TCF categories.
 * - Correlation_function_category: A string describing the type of the TCF to report. The number of lines with `Correlation_function_category = <string>` should be exactly the same as `Number_of_TCFs`. See `correlationFunctionCategory_factory()` for supported TCF categories.
 */
void setup_parser(char* setup_file, struct setup_definition* setup, int* nbatch, unsigned int* seed, char* output, int flag_print, int MPI_rank, int ndph);

/**
 * @brief Select the modules and functions of system according to the input string
 * 
 * @param[in] buffer        A string of name of the system category
 * @param[out] setup        A typed pointer to the system setup to be rewritten with function pointers
 * @return int              Index of the system category, or -1 if the name of the system category is not recognized.
 * 
 * @details
 * The function is defined in `source/factory/system_category_factory.c`
 * This function selects the modules and functions of system according to the input string, and rewrites the function pointers of system in the setup struct. The supported system categories are listed below,
 */
int systemCategory_factory(char* buffer, struct setup_definition* setup);

/**
 * @brief Select the modules and functions of nuclear initial condition according to the input string
 * 
 * @param[in] buffer        A string of name of the nuclear initial condition category
 * @param[out] setup        A typed pointer to the system setup to be rewritten with function pointers
 * @return int              Index of the nuclear initial condition category, or -1 if the name of the nuclear initial condition category is not recognized.
 * 
 * @details
 * This function is defined in `source/factory/nuclear_initial_condition_category_factory.c`.
 * This function selects the modules and functions of nuclear initial condition according to the input string, and rewrites the function pointers of nuclear initial condition in the setup struct. The supported nuclear initial condition categories are listed below,
 */
int nuclearInitialConditionCategory_factory(char* buffer, struct setup_definition* setup);

/**
 * @brief Select the modules and functions of dynamics according to the input string
 * 
 * @param[in] buffer        A string of name of the dynamics
 * @param[out] setup        A typed pointer to the system setup to be rewritten with function pointers
 * @return int              Index of the dynamics category, or -1 if the name of the dynamics category is not recognized.
 * 
 * @details
 * This function is defined in `source/factory/dynamics_category_factory.c`.
 * This function selects the modules and functions of dynamics according to the input string, and rewrites the function pointers of dynamics in the setup struct. The supported dynamics categories are listed below,
 */
int dynamicsCategory_factory(char* buffer, struct setup_definition* setup);

/**
 * @brief Select the modules and functions of electronic initial condition according to the input string
 * 
 * @param[in] buffer        A string of name of the electronic initial condition
 * @param[out] setup        A typed pointer to the system setup to be rewritten with function pointers
 * @return int              Index of the electronic initial condition category, or -1 if the name of the electronic initial condition category is not recognized.
 * 
 * @details
 * This function is defined in `source/factory/eic_category_factory.c`.
 * This function selects the modules and functions of electronic initial condition according to the input string, and rewrites the function pointers of electronic initial condition in the setup struct. The supported electronic initial condition categories are listed below,
 */
int electronicInitialConditionCategory_factory(char* buffer, struct setup_definition* setup);

/**
 * @brief Select the modules and functions of correlation function according to the input string
 * 
 * @param[in] buffer        A string of name of the correlation function category
 * @param[out] setup        A typed pointer to the system setup to be rewritten with function pointers
 * @return int              Index of the correlation function category, or -1 if the name of the correlation function category is not recognized.
 * 
 * @details
 * This function is defined in `source/factory/correlation_function_category_factory.c`.
 * This function selects the modules and functions of correlation function according to the input string, and rewrites the function pointers of correlation function in the setup struct. The supported correlation function categories are listed below,
 */
int correlationFunctionCategory_factory(char* buffer, struct setup_definition* setup, int iTCF);

/**
 * @brief Deallocates a setup struct on host
 * 
 * @param [in] setup        A typed pointer to the setup struct to be deallocated
 */
void host_setup_deallocator(struct setup_definition* setup);

/**
 * @brief Broadcasts a setup struct from host to device (called on host)
 * 
 * @param[in] setup_src     A typed pointer to the setup struct (on host) to be broadcasted
 * @param[out] setup_dst    A typed pointer to the setup struct (on device) to be allocated and to receive the broadcasted setup
 */
void host_setup_broadcaster(struct setup_definition* setup_src, struct setup_definition* setup_dst);

#endif // _HNAF_UTIL_SETUP_PARSER_H_