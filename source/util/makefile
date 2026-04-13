TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

CC_SYSTEM_HOST = $(HOST_CC) $(HOST_CFLAGS) -c ./host/host_$(1)_util.c -o host_$(1)_util.o
CC_SYSTEM_DEVICE = $(DEVICE_CC) $(DEVICE_CFLAGS) -c ./device/device_$(1)_util.c -o device_$(1)_util.o

.PHONY: all
all: dynamical_variables
	$(AR) -rcs libutil.a *.o
	cp libutil.a $(TOPSRCDIR)/$(BUILDDIR)/libutil.a

.PHONY: dynamical_variables
dynamical_variables:
	$(call CC_SYSTEM_DEVICE,dynamical_variables)

.PHONY: clean
clean:
	rm *.o *.a