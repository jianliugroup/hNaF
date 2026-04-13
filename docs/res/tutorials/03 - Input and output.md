On reading this section, we assume you have already run the example `hello_world`. If not, you may turn back to the previous section and run your first hNaF task.

You may notice the running command of hNaF in the previous example looks like (on ignoring the redirection `> py24LVCM.log`, which is the log of the program)
```
hNaF.out setup.sin py24LVCM.ssys ground_state_wigner.snic uniform_domination_rescaled.seic nafcv.sdyn tcfs.stcf
```
Following the programming model of hNaF, the input can be organized in
```
hNaF.out <setup_input> <system_input> <nic_input> <eic_input> <dynamics_input> <tcf_input>
```
The main output is defined in the setup input, which is (in this example) `nafhw_py24LVCM.bin` defined as the following line in `setup.sin`,
```
Output = nafhw_py24LVCM.bin
```
This section mainly discusses the setup input and the main output, while meanings and examples of the rest could be found in API documentation and examples. Still, we first list the essential informations that each input file should provide,

- setup input: Defines the task information, computational resources, output path, time step of dynamics and of tcfs, total time, and which modules should be called.
- system input: Defines the essentials of a system, including number of nuclear modes and electronic states, parameters of a model, nuclear mass, etc.
- nic input: Defines the essentials to generate initial condition of the nuclear DOFs, such as temperature and harmonic frequencies of the equilibrium wigner function of a harmonic oscillator.
- eic input: Defines the essentials to generate initial condition of the electronic DOFs, such as the initial state / density matrix and phase space parameters.
- dynamics input: Defines the essentials to run dynamics, such as representations and phase space parameters.
- TCF input: Defines the essentials to calculate time correlation functions, such as phase space parameters of electronic DOFs and indices of nuclear modes to report.

Also some principles of all input files are

- Input should be in *atomic unit*.
- Each keyword should be strictly the same (including the capital letters, underlines and order) as defined in corresponding parsers.
- If an item needs defining, the following format should be used (with "space-equal-space"), e.g. (in `setup.sin`)
```
Correlation_function_category = hill_window
```
- If a list needs defining, the caption keyword should be defined. e.g. (in `setup.sin`)
```
Correlation_function_category_list
Correlation_function_category = hill_window
Correlation_function_category = nuclear
```
or (in `tcfs.stcf`)
```
Mode_list
1 1
```
## The setup input

The setup input defines the global information and workflow, i.e., the specific modules to call.

In the example the setup input is like this,
```
Title = nafhw_py24LVCM
Output = nafhw_py24LVCM.bin
Number_of_initial_conditions_per_batch = 1400
Number_of_batches = 6
RNG_seed = 01134
Total_time = 20670.686668
Time_step = 0.413414
Number_of_steps_per_sample = 50
System_category = spin_boson
Nuclear_initial_condition_category = ground_state_wigner
Dynamics_category = naf
Electronic_initial_condition_category = uniform_domination_rescaled
Number_of_TCFs = 2
Correlation_function_category_list
Correlation_function_category = hill_window
Correlation_function_category = nuclear
```
All legal setup inputs should be in the following format,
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
### Title subsection

The title subsection is
```
Title = <string, title of the task>
Output = <string, the path of the output binary>
```
with the example to be
```
Title = nafhw_py24LVCM
Output = nafhw_py24LVCM.bin
```
The title does nothing but is printed in the log as follows,
```
[INFO] Running with 6 MPI processes

=========== hNaF-NaD V1.0.0.0 ===========

---------------- Setup phase ----------------

Title                                      nafhw_py24LVCM

Output                                     nafhw_py24LVCM.bin
```
The output records the target path of the outputed binary. For example, in the example a binary file named "nafhw_py24LVCM.bin" containing results is generated.
### Computation resource and scale subsection

The computation resource and scale subsection contains
```
Number_of_initial_conditions_per_batch = <int, number of trajectories per device>
Number_of_batches = <int, number of hosts>
```
where in the example it is
```
Number_of_initial_conditions_per_batch = 1400
Number_of_batches = 6
```
Here we send *all* devices with an *equal amount* of tasks. Hence, the total number of trajectory run is
$$
N_\textrm{traj,total} = N_\textrm{host} \times \mathscr{C} \times N_\textrm{traj,per device}
$$
where $\mathscr{C}$ is the number of devices on a host. For example, for common commercial platforms $\mathscr{C} = 1$, while on Sunway platforms, $\mathscr{C}=64$ as each MPE manages 64 CPEs on the SW-26010-like many-core processors. Hence, $N_\textrm{traj,total}$ must be divisible by $\mathscr{C}$.
### RNG Seed and RNG model

hNaF requires a single seed to generate RNGs. It is just like as follows,
```
RNG_seed = <int, seed of RNG>
```
which in the example is (just forget about the heading '0', which is added just because that's the reflection of 'hello')
```
RNG_seed = 01134
```
Here more about our parallel random number generator is needed discussing. The RNG model we used is a three-layered model, including a minstd_rand0 RNG (H1) and a mt19937 RNG (H2) on host and a minstd_rand0 RNG (D) on each device. The logic is as follows,
- H1-RNG is initialized with the random seed from the setup input, and is to generate seeds for H2-RNGs.
- H2-RNG on the k-th host is initialized with the k-th element of the random sequence of H1-RNG. Firstly, H2-RNG generates C seeds for D-RNGs on the corresponding devices. After that, H2-RNG is used to generate common random numbers on host.
- D-RNG on the l-th device of the k-th host is initialized with the l-th element of the random sequence of the k-th H2-RNG. Then, D-RNG generates common random numbers on device.
Hence, on host one should call functions like `_HOST_MT19937_genrand32_int32()` after generating seeds for D-RNG, while on device functions like `_DEVICE_MINSTD_RAND0_genrand32_int32()` should be called. On the other hand, calling functions like `_HOST_MINSTD_RAND0_genrand32_int32()` are prohibited.
### Time subsection

The time subsection in hNaF should be like this,
```
Total_time = 20670.686668
Time_step = 0.413414
Number_of_steps_per_sample = 50
```
where in the example it is
```
Total_time = 20670.686668
Time_step = 0.413414
Number_of_steps_per_sample = 50
```
The total time is the total time of the process to be simulated (in atomic unit), while the keyword "Time_step" is the dynamical time step (also in atomic unit). Note that a large time step parameter may cause convergence problem of the discrete integration of dynamics, which is a common sense in the molecular dynamics regime.
The keyword "Number_of_steps_per_sample" defines how many steps between two adjacant samples (TCF reports, snapshots or "prints") are needed. Lowering this parameter gives you detailed dynamics at only *storage costs* (both disk and memory).
The time subsection gives two derived parameters. For example, in the log of the example the time subsection is reported as
```
Total_time                                 2.067069e+04

Time_step                                  4.134140e-01

Number_of_steps_per_sample                 50

Number_of_steps                            50049

Number_of_samples                          1001
```
Note that a `Number_of_steps` and a `Number_of_samples` are reported. An extra step / sample is always added after flooring. You can look up the logs for these two parameters and use them to calculate size of your output instead of calculating them manually.
### Factory subsection

The factory subsection selects which specific module hNaF calls. As our nonadiabatic dynamics is separated into five independent modules, all five parts have to be specified (in the following format)
```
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
which in our example is
```
System_category = spin_boson
Nuclear_initial_condition_category = ground_state_wigner
Dynamics_category = naf
Electronic_initial_condition_category = uniform_domination_rescaled
Number_of_TCFs = 2
Correlation_function_category_list
Correlation_function_category = hill_window
Correlation_function_category = nuclear
```
The order of specifying modules is sys -> nic -> dyn -> eic -> tcfs. Note that there could be more than 1 TCF modules (for example, in those cases when both nuclear information and electronic information are needed), and every TCF contributes to the size of a sample. The total size of the sample contributed from all TCFs are computed after every TCFs have been defined, and is reported as the *last* element in listTCFSize in the "Summary of TCFs" section of the log. In our example it is 11 in the following report,
```
------------------ Summary of TCFs ------------------

nTCFs                                                2

listTCFSize

9   11
```
where the hill window TCF contributes 9 doubles, and the nuclear TCF (set to report R and P of a specific mode) contributes 2 doubles. Then $L_\textrm{sample, TCF}=11$ .

For available modules, see documentation for the factory functions. 
## Log and output

hNaF have two outputs. One is log to the standard output, recording the input and derived parameters, program workflow and timing. By using `>` to redirect `stdout`, one can save logs to files. The second part is a binary file containing all the TCF snapshots at selected time steps. Currently all elements of the binary are in double type, and the data is reported in chronological order with each snapshot ordered in `{Time, TCF[0][0], TCF[0][1], ..., TCF[nTCFs-1][listTCFSize[nTCFs-1]-listTCFSize[nTCFs-2]]}`. The total length is
$$
L_\textrm{result} = N_\mathrm{samples}(1+L_\textrm{sample, TCF})
$$
where $N_\mathrm{samples}$ is `Number_of_samples` in the log.

## Related files

The setup parser is defined in `source/parser/host/host_setup_parser.c`, while the factory functions are defined in `source/factory`.

