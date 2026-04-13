# 04 - Implementing new modules

In this section we discuss how our modules work and how to implement new modules. Modules in hNaF is a collection of data structures and functions (as required in the setup struct) defining the whole independent-trajectory-based nonadiabatic dynamics simulation.

## List of entities

In hNaF, there are currently five types of modules (system, nic, dynamics, eic, tcf). All entities that a module must implement are listed below,

**List of common entities of modules**

- A struct containing all parameters defining a module
	- The name should be `<name>_<type>`
- Functions that manipulate the struct, including
	- Allocator on host and *that* on device
		- Allocates the struct itself
		- Does not allocate the members
		- The name format and type should be in
			```
			void* <host/device>_<name>_<type>_allocator();
			```
		- Host and device may use two different functions to manipulate memory or to communicate, so there are two functions to implement (and so are those with "on host and *that* on device")
		- Device functions must be wrapped in a macro `_DEVICE_FUNCTION(...)` in all `.h`-headers, and in all `.c`-sources on host, but *not* in `.c`-sources on device.
	- Parser on host
		- Parses an input file and read parameters
		- Allocate member pointers with respect to the parameters
		- Initialize all members
		- Output the parsed parameters and derived parameters
		- The name format and type should be in (for parameter list please see definition of setup struct)
			```c
			void host_<name>_<type>_parser(...);
			```
	- Deallocator on host and *that* on device
		- Deallocates the members
		- Does not deallocate the struct itself
		- The name format and type should be in
			```c
			void <host/device>_<name>_<type>_deallocator(void*);
			```
	- Broadcaster on host and *that* on device
		- Broadcasts (copies) the struct from host to device
		- On most platforms this includes a device function allocating and copying data structure from host to device, and an empty host function
		- The name format and type should be in
			```c
			void <host/device>_<name>_<type>_broadcaster(void*);
			```

**List of special entities of modules in "system" type**

- Functions that are determined by the system struct only, including
	- A force field function that generates Hamiltonian and its derivatives in either adiabatic or diabatic representation on device
		- The function is declared to be
			```c
			void _DEVICE_FUNCTION(device_<name>_system_force_field)(
			    void* system, // pointer to system
			    double* locNuclearX, // array of nuclear coordinates
			    double* locNuclearP, // array of nuclear momentum
			    dcmplx* locdiabPotential, // array of diabatic Hamiltonian matrix
			    dcmplx* locdiabdV, // array of dH/dR
			    double* locadiaPotential, // array of adiabatic Hamiltonian
			    double* locadiadV, // array of dE/dR
			    dcmplx* locNADC1 // the 1st (vector) nonadiabatic coupling
			);
			```
		- The function must generate either `(locdiabPotential, locdiabdV)` under diabatic representation, or `(locadiaPotential, locadiadV, locNADC1)` under adiabatic representation. The size of the returned array must be of either `(nF*nF, nF*nF*nN)` or `(nF,nF*nN,nF*nF*nN)`.
		- The representation of system must be defined in parser.
	- The parser must define the following constants in the setup struct
		- Size of the system struct `_PURE_ELECTRONIC_SETUP_->systemSize`
		- Number of electronic states `_PURE_ELECTRONIC_SETUP_->nF`
		- Number of nuclear modes ` _PURE_ELECTRONIC_SETUP_->nN`
		- Representation of system `_PURE_ELECTRONIC_SETUP_->representationSystem` (0 for diabatic and 1 for adiabatic)
	- The frequency of harmonic oscillators (or some effective oscillators) of the system
		- This is used in nuclear initial conditions based on harmonic oscillators.
		- The name of the function is `double* device_<name>_system_frequency(void*)`
	- The inverse temperature of modes of the system
		- This is used in nuclear initial conditions based on equilibrium distribution.
		- The name of the function is `double* device_<name>_system_beta(void*)`
	- The mass of modes of the system
		- This is used in nuclear initial conditions with mass, and is also used in dynamics.
		- The name of the function is `double* device_<name>_system_mass(void*)`

**List of special entities of modules in "nic" type**

- Functions that are determined by the nic struct only, including
	- The initializer of nuclear momentum and coordinates
		- The name of the function is `void device_<name>_nic_initializer(void* nic, void* dynamical_variables)`
	- The parser includes size of the nic struct in the setup struct.

**List of special entities of modules in "dynamics" type**

- Functions that are determined by the dynamics struct only, including
	- The dynamics function with a certain number of steps (0 for the initialization of auxiliary variables in dynamical_variables) is named with `device_<name>_dynamics_run(void* dynamics, void* setup, void* system, void* dynamical_variables, long long int nStep)`
	- The parser includes size of the dynamics struct in the setup struct.

**List of special entities of modules in "eic" type**

- Functions that are determined by the eic struct only, including
	- The initializer of electronic variables
		- The name of the function is `void device_<name>_eic_initializer(void* eic, void* dynamical_variables)`
	- The parser includes size of the eic struct in the setup struct and representation of the electronic initial condition.

**List of special entities of modules in "tcf" type**

- Functions that are determined by the tcf struct only, including
	- An initializer calculating auxiliary variables of TCF, serving as the initial part of the estimator
		- The name of the function is `void device_<name>_tcf_initializer(void* tcf, void* dynamical_variables)`
		- Also sometimes this is calculated in eic.
		- TODO. Rewrite all initial weight estimation in eic to TCF
	- The estimator of TCF
		- The name of the function is `void device_<name>_tcf_tcf(void* tcf, void* dynamical_variables, double* tcf_result, void* electronic_tcf)`
		- Parameter `tcf` is the void pointer to the time correlation function struct itself
		- Parameter `dynamical_variables` is the void pointer to the dynamical variables struct
		- Parameter `tcf_result` is the double pointer to the tcf results to be written ((shifted) start of the array)
		- Parameter `electronic_tcf` is the void pointer to the *start* of the result section of electronic TCFs in *double*.
	- A TCF parser should define the size of the TCF struct, representation of TCFs and the size in double of the result, in the setup struct.
## A general example: Implementing a new NIC

We take reading initial conditions for example. Suppose we have generated a set of nuclear configurations from a semi-classical-like sampling or a set of electronic configurations from a new sampling method that is hard to cast. If is hard to implement the sampling algorithm to hNaF in C, we can expect to export them into binary files and ask hNaF to read them. Following this idea, we implement a nuclear initial condition module and an electronic initial condition module.

To implement a module, the following checklist should be done,

1. Write a new header named `<name>_<type>.h` under `include/<type>` that declares the struct and all the essential functions
2. Include the header into `include/<type>.h`
3. Make a new directory under `source/<type>`, and make two directories `host` and `device`
4. Implement the host functions in `source/<type>/host/host_<name>_<type>.c`
5. Implement the device functions in `source/<type>/device/device_<name>_<type>.c` (as they will be compiled using two different compilers in general)
6. Register the method into the corresponidng factory function in `source/factory/<type>_category_factory.c`
7. Add the compiling instructions in the corresponding `makefile` in `source/<type>`

Some of best practice is listed below,

1. Basing on the existing modules helps. Copy the header and sources of an existing simple module and rename all the names.
2. Use defined macros to simplify coding.
3. Use as less memory on device as possible.
4. Use doxygen-styled comments to make your code easier to read.

We already know the following information,
- Number of trajectories
	- Number of hosts
	- Number of initial condition per device
	- Number of devices per host
- Number of electronic states
- Number of nuclear modes
Then what we want to do is to read a binary of doubles, (mode 0 of the 0-th trajectory, mode 1 of the 0-th trajectory, ...), onto host, and send the array *needed only* to device.

### Making templates

The new nuclear initial conditon category is named as `from_file`. The first thing is to copy the following files,
```bash
cp include/nic/single_point_nic.h include/nic/from_file_nic.h

mkdir source/nic/from_file
mkdir source/nic/from_file/host
mkdir source/nic/from_file/device
cp source/nic/single_point/host/host_single_point_nic.c source/nic/from_file/host/host_from_file_nic.c
cp source/nic/single_point/device/device_single_point_nic.c source/nic/from_file/device/device_from_file_nic.c
```
Then, change all `SINGLE_POINT` to `FROM_FILE` and `single_point` to `from_file` in these files,
```bash
sed -i 's/SINGLE_POINT/FROM_FILE/g' include/nic/from_file_nic.h
sed -i 's/SINGLE_POINT/FROM_FILE/g' source/nic/from_file/host/host_from_file_nic.c
sed -i 's/SINGLE_POINT/FROM_FILE/g' source/nic/from_file/device/device_from_file_nic.c

sed -i 's/single_point/from_file/g' include/nic/from_file_nic.h
sed -i 's/single_point/from_file/g' source/nic/from_file/host/host_from_file_nic.c
sed -i 's/single_point/from_file/g' source/nic/from_file/device/device_from_file_nic.c
```
### Registering headers, functions and makefiles

Add the following line to include the header into `include/nic.h`,
```c
#include "nic/from_file_nic.h"
```
Add the following block into a conditional branch to register all functions in `source/factory/nic_category_factory.c` (note that one have to modify comments, length of strncmp and the returned index)
```c
 if(/* blah blah */) {
	 /* The existing branches */
 } else if(strncmp("from_file", buffer, 10) == 0) { // NOTE that length of strncmp should be modified. Do not forget "\0"!
        /** (NOTE that you are always recommended to write comments!)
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

        return 5; // NOTE that the returned index should be modified.
} else if(/* blah blah */) {
	 /* The existing branches */
}
```
Finally, add the target `from_file` to the target `all`,
```make
all: equilibrium_wigner ground_state_wigner equilibrium_classical single_point from_file
```
and complete the target of `from_file` by adding a .PHONY target,
```make
.PHONY: from_file
from_file:
    $(call CC_SYSTEM_HOST,from_file)
    $(call CC_SYSTEM_DEVICE,from_file)
```

## Implementing source

### Organizing struct

In our new nic, the following data should be specified: number of nuclear modes, number of device per host, number of initial conditions per batch (these three numbers define how big the data is) and an initial condition list (of length (`ndph*nicpb*2*nN`) ). Thus the struct is designed to be

```d
struct from_file_nic {
    int nN;                                     // number of modes
    int ndph;                                   // number of dph
    int nicpb;                                  // number of initial conditions per batch
    double* icList;                             // array of initial conditions of (number of devices per host)*nicpb*nN
};
```
The two allocators allocate the *struct* only, not the arrays,
```c
void* host_from_file_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_HOST_(nic,void,1,sizeof(struct from_file_nic))
    return nic;
}
```
```c
void* device_from_file_nic_allocator() {
    void* nic;
    _SAFE_MALLOC_DEVICE_(nic,void,1,sizeof(struct from_file_nic));
    return nic;
}
```
But the deallocator MUST deallocate not only the struct, but also the arrays and the sub-structures,
```c
void host_from_file_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_FROM_FILE_NIC_->icList);
    free(_FROM_FILE_NIC_); nic = NULL;
    return;
}
```
```c
void device_from_file_nic_deallocator(
    void* nic
) {
    _SAFE_FREE(_FROM_FILE_NIC_->icList);
    free(_FROM_FILE_NIC_); nic = NULL;
    return;
}
```
The broadcasters discusses how to copy the nic struct from host to device. In most cases nothing is done on the host size,
```c
void host_from_file_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    // nothing is done.
    return;
}
```
and copy (along with the allocation of sub-structures) is done on the device size.
```c
void device_from_file_nic_broadcaster(
    void* nic_src,
    void* nic_dst
) {
    memcpy(nic_dst,nic_src,sizeof(struct from_file_nic));
    _SAFE_MALLOC_DEVICE_(
        _FROM_FILE_NIC_DST_->icList,
        double,
        _FROM_FILE_NIC_DST_->ndph
            *_FROM_FILE_NIC_DST_->nicpb
            * 2
            *_FROM_FILE_NIC_DST_->nN,
        sizeof(double)
    );

    memcpy(
        _FROM_FILE_NIC_DST_->icList,
        _FROM_FILE_NIC_SRC_->icList,
        _FROM_FILE_NIC_DST_->ndph
            *_FROM_FILE_NIC_DST_->nicpb
            * 2
            *_FROM_FILE_NIC_DST_->nN
        *sizeof(double)
    );
  
    return;
  
}
```
The parser reads all necessary information from an input file and prepares the information and I/Os. In this case, it reads the name of the data and reads the corresponding data,
```c
void host_from_file_nic_parser(
    char* nic_file,
    void* setup,
    void* system,
    void* nic,
    int flag_print
) {

    if(flag_print) printf("-------- NIC phase from_file -------\n");
    _FROM_FILE_SETUP_->nuclearInitialConditionSize = sizeof(struct from_file_nic);

    FILE* fp;
    char buffer[256];
    int signalRead;
    fp = fopen(nic_file, "r");
    
    if(fp == NULL) {
        printf("[ERROR] from_file_parser(): Cannot open the file %s\n", nic_file);
        printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    _FROM_FILE_NIC_->nN = _FROM_FILE_SETUP_->nN;
    _FROM_FILE_NIC_->ndph = _FROM_FILE_SETUP_->ndph;
    _FROM_FILE_NIC_->nicpb = _FROM_FILE_SETUP_->nicpb;

    _SAFE_MALLOC_HOST_(
        _FROM_FILE_NIC_->icList,
        double,
        _FROM_FILE_NIC_->ndph
            * _FROM_FILE_NIC_->nicpb
            * 2
            * _FROM_FILE_NIC_->nN,
        sizeof(double)
    );

    signalRead = fscanf(fp, "File = %s\n", buffer);
    if(signalRead != 1) {
        printf("[ERROR] from_file_parser(): Cannot read the name of the file (File)\n");
        printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("File = %s\n", buffer);

    FILE* fp_nic = fopen(buffer, "rb");
    if(fp_nic == NULL) {
        printf("[ERROR] from_file_parser(): Cannot open the file %s\n", buffer);
        printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fseek(
        fp_nic,
        _FROM_FILE_SETUP_->MPI_rank
            * _FROM_FILE_NIC_->ndph
            * _FROM_FILE_NIC_->nicpb
            * 2
            * _FROM_FILE_NIC_->nN
            * sizeof(double),
        SEEK_SET
    );

    if(signalRead != 0) {
        printf("[ERROR] from_file_parser(): Cannot seek to the position of thread %d in the file %s\n", _FROM_FILE_SETUP_->MPI_rank, buffer);
        printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    size_t nread = fread(
        _FROM_FILE_NIC_->icList,
        sizeof(double),
        _FROM_FILE_NIC_->ndph
            * _FROM_FILE_NIC_->nicpb
            * 2
            * _FROM_FILE_NIC_->nN,
        fp_nic
    );

    if(nread != _FROM_FILE_NIC_->ndph
        * _FROM_FILE_NIC_->nicpb
        * 2
        * _FROM_FILE_NIC_->nN
    ) {
        printf("[ERROR] from_file_parser(): Cannot read the initial condition data from the file %s\n", buffer);
        printf("[ERROR] from_file_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    fclose(fp_nic);
    fclose(fp);
    return;
    
}
```
Finally, the initial condition gives the corresponding values into `_DYNVAR_`
```c
void device_from_file_nic_initializer(
    void* nic,
    void* dynamical_variables
) {
    if(_FROM_FILE_DYNVAR_->locNuclearX == NULL) { _SAFE_MALLOC_DEVICE_(_FROM_FILE_DYNVAR_->locNuclearX,double,_FROM_FILE_NIC_->nN,sizeof(double)); }
    if(_FROM_FILE_DYNVAR_->locNuclearP == NULL) { _SAFE_MALLOC_DEVICE_(_FROM_FILE_DYNVAR_->locNuclearP,double,_FROM_FILE_NIC_->nN,sizeof(double)); }
    for(int nk = 0; nk < _FROM_FILE_NIC_->nN; nk++) {
        _FROM_FILE_DYNVAR_->locNuclearX[nk] = _FROM_FILE_NIC_->icList[
            _FROM_FILE_DYNVAR_->deviceIndex
                * _FROM_FILE_NIC_->nicpb
                * 2
                * _FROM_FILE_NIC_->nN
            + _FROM_FILE_DYNVAR_->icIndex
                * 2
                * _FROM_FILE_NIC_->nN
            + nk
        ];
        _FROM_FILE_DYNVAR_->locNuclearP[nk] = _FROM_FILE_NIC_->icList[
            _FROM_FILE_DYNVAR_->deviceIndex
                * _FROM_FILE_NIC_->nicpb
                * 2
                * _FROM_FILE_NIC_->nN
            + _FROM_FILE_DYNVAR_->icIndex
                * 2
                * _FROM_FILE_NIC_->nN
            + _FROM_FILE_NIC_->nN
            + nk
        ];
    }
    return;
}
```

## Tips of implementing EIC, force field, TCF and dynamics

- General tips
	- Use preset macros suchas `_SAFE_FREE, _SAFE_MALLOC_(HOST/DEVICE)_` and so on to simplify coding (as you do not have to deal with implementing on cross-platforms)
	- Refer to existing examples when you implement a new module
	- Deallocate every structure you allocated in parser/broadcaster in deallocator, and deallocate every structure you allocated in common functions
- On EIC
	- EIC requires a density matrix as it partially covers calculating the initial part of meyer_miller TCF. This is not planned to be removed in this version, but is a "TODO" in next versions.
- On force field
	- Storing a small amount of constants in macros is recommended, while for a large amount we always recommend writing them *inside* the functions.
- On TCF
	- TCF have to deal with some `auxiliary_weight` in some special cases.
	- The TCFs supported now are with the difference of 'pop-pop,pop-coh,coh-pop and coh-coh', but in this released version only `pop-pop/coh` is reliable. The `coh-pop/coh` cases needs a major modification to existing hNaF and is given upon request.
- On dynamics
	- Consider to use existing functions in `dynamics_kernel.h` first.
	- Always remember to deallocate everything you have allocated.


