# 02 - Installation and the first example

## Configuring makefile

hNaF uses makefile to compile. To compile hNaF, `MPI` and `LAPACK` (with `LAPACKE` interface) are needed. If you have already installed the intel oneAPI, you can modify the first line of `make.inc` to
```bash
platform = intel # modify this

# blah blah
```
If you want to use `gcc` with manually-compiled `LAPACK` (with `LAPACKE` interface [The LAPACKE C Interface to LAPACK](https://netlib.org/lapack/lapacke.html)), follow the following modifications to `make.inc`,
```bash
platform = x86 # modify this
SHELL = /bin/sh
BUILDDIR = build

HNAF_LIBS = -lparser -lfactory -lsystem -lnic -leic -ltcf -ldynamics -lutil -lnumerical

ifeq ($(platform), x86)

    HOST_CC = mpicc
    HOST_CXX = mpicxx
    DEVICE_CC = mpicc
    HYBRID_CC = mpicc

    HOST_CFLAGS = -lm -O3
    DEVICE_CFLAGS = -lm -O3
    HYBRID_CFLAGS = -lm -O3

    LAPACK_LIBS = -llapacke -llapack -lrefblas -lgfortran -lm
    LAPACK_PATH = <LAPACK_PATH> # modify this to your LAPACK library path

    LD = ld
    AR = ar
    RANLIB = ranlib

    TEST_RUN = mpirun $(3) $(1).out $(2) >$(1).log 2>$(1).err
    TEST_RUN2 = mpirun $(3) $(1).out $(2) >$(4).log 2>$(4).err
    SUBMIT_PARAMS = 
    
# blah blah
```
If you need to compile on heterogeneous platforms, only Sunway platform is available now, which can be compiled using the `sw` option. Note that the LAPACK library should be built on *device*. Other general heterogeneous platforms are not supported yet, but the following trials would be useful,
- Modify `hNaF_host.c` and `hNaF_device.c` to support your heterogeneous API.
- Build a `LAPACK` under device.
- Modify `make.inc`.
## Compiling hNaF

On configuring `make.inc`, type `make install` under the root directory of `hNaF`. If everything goes well, an executable `hNaF.out` should be generated under the `./build` directory.

## Running the first example

We have left some examples under the `./examples` directory. The first example is in `./examples/hello_world`, where a ultrafast relaxation of a 24-mode pyrazine LVCM is simulated with NaF-HW.

We leave the sample results `nafhw_py24LVCM.bin` and `py24LVCM.log` together with the data processing scripts `collect.ipynb` and its output `py24LVCM.npz` as an example to data processing, but you can write your own data processing scripts after reading the next tutorial.

The first example can be executed by running `test_sub.sh`, where a 6-thread paralleling by MPI on x86 platform is performed with 8400 trajectories in total. A few minutes are needed to run the result with intel oneAPI in wsl on Intel i9-13900HX.

## Other examples

We provide our inputs of the following paper(s) with hNaF under `examples` as examples of hNaF itself and its corresponding modules,

1. B. Wu, B. Li, X. He, X. Cheng, J. Ren, Jian Liu*, J. Chem. Theory Comput., 21(8), 3775-3813 (2025).

**IMPORTANT NOTE**
The parameters are of the origin article on the new Sunway platform with a ultra-large scale. The scale of the computation should be modified on your own computer, or it may take a *really expensive* cost. Also you should modify the scripts to run on x86 platforms.

As the program renames most approaches and variables for readilibility, some bugs could occur. We welcome issues and bug reports with inputs and logs (and any modification you have done to hNaF). Also note that though methods are renamed, some names of correlation functions in our test case is left unchanged (such as "nw" corresponding to the hill window function "HW" and "cw2" corresponds to "cx2".) Further details are provided in the documentation of corresponding modules.
