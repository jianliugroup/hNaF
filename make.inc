platform = intel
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
    LAPACK_PATH = <LAPACK_PATH>

    LD = ld
    AR = ar
    RANLIB = ranlib

    TEST_RUN = mpirun $(3) $(1).out $(2) >$(1).log 2>$(1).err
    TEST_RUN2 = mpirun $(3) $(1).out $(2) >$(4).log 2>$(4).err
    SUBMIT_PARAMS = 

else ifeq ($(platform), sw)

    HOST_CC = mpicc
    HOST_CXX = mpicxx
    DEVICE_CC = sw9gcc
    HYBRID_CC = mpicc

    LD = swld
    AR = swar
    RANLIB = swranlib

    LAPACK_LIBS = -llapacked -llapackd -lrefblasd -lgfortran_slave -lm_slave
    LAPACK_PATH = <DEVICE_LAPACK_PATH>

    HOST_CFLAGS = -lm -mieee -D__CC_HETERO__
    DEVICE_CFLAGS = -lm -mslave -mieee -D__CC_HETERO__
    HYBRID_CFLAGS = -lm -lm_slave -mhybrid -mieee -D__CC_HETERO__

    TEST_RUN = bsub -b -J "$(1)" -o $(1).log $(3) $(shell pwd)/$(1).out $(2)
    SUBMIT_PARAMS = -n 1 -cgsp 64 -cross_size 1024 -q <QUEUE>
    TEST_RUN2 = bsub -b -J "$(1)" -o $(4).log $(3) $(shell pwd)/$(1).out $(2)
    SUBMIT_PARAMS = -n 1 -cgsp 64 -cross_size 1024 -q <QUEUE>

else ifeq ($(platform), sw_opt)

    HOST_CC = mpicc
    HOST_CXX = mpicxx
    DEVICE_CC = sw9gcc
    HYBRID_CC = mpicc

    LD = swld
    AR = swar
    RANLIB = swranlib

    LAPACK_LIBS = -llapacked -llapackd -lrefblasd -lgfortran_slave -lm_slave
    LAPACK_PATH = <DEVICE_O3_LAPACK_PATH>

    HOST_CFLAGS = -lm -mieee -D__CC_HETERO__ -O3
    DEVICE_CFLAGS = -lm -mslave -mieee -D__CC_HETERO__ -O3
    HYBRID_CFLAGS = -lm -lm_slave -mhybrid -mieee -D__CC_HETERO__ -O3

    TEST_RUN = bsub -b -J "$(1)" -o $(1).log $(3) $(shell pwd)/$(1).out $(2)
    SUBMIT_PARAMS = -n 1 -cgsp 64 -cross_size 1024 -q <QUEUE>
    TEST_RUN2 = bsub -b -J "$(1)" -o $(4).log $(3) $(shell pwd)/$(1).out $(2)
    SUBMIT_PARAMS = -n 1 -cgsp 64 -cross_size 1024 -q <QUEUE>

else ifeq ($(platform), intel)

    HOST_CC = mpiicx
    HOST_CXX = mpiicpx
    DEVICE_CC = mpiicx
    HYBRID_CC = mpiicx

    HOST_CFLAGS = -lm -O3 -Wparentheses-equality -g -Wno-unused-command-line-argument
    DEVICE_CFLAGS = -lm -O3 -Wparentheses-equality -g -Wno-unused-command-line-argument
    HYBRID_CFLAGS = -lm -O3 -Wparentheses-equality -g -Wno-unused-command-line-argument

    LAPACK_LIBS = -qmkl=sequential
    LAPACK_PATH = 
    
    LD = ld
    AR = ar
    RANLIB = ranlib

    TEST_RUN = mpirun $(3) $(1).out $(2) >$(1).log 2>$(1).err
    TEST_RUN2 = mpirun $(3) $(1).out $(2) >$(4).log 2>$(4).err
    SUBMIT_PARAMS = 

endif
