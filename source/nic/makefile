TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

CC_SYSTEM_HOST = $(HOST_CC) $(HOST_CFLAGS) -c ./$(1)/host/host_$(1)_nic.c -o host_$(1)_nic.o
CC_SYSTEM_DEVICE = $(DEVICE_CC) $(DEVICE_CFLAGS) -c ./$(1)/device/device_$(1)_nic.c -o device_$(1)_nic.o

.PHONY: all
all: equilibrium_wigner ground_state_wigner equilibrium_classical single_point from_file
	$(AR) -rcs libnic.a *.o
	cp libnic.a $(TOPSRCDIR)/$(BUILDDIR)/libnic.a

.PHONY: equilibrium_wigner
equilibrium_wigner:
	$(call CC_SYSTEM_HOST,equilibrium_wigner)
	$(call CC_SYSTEM_DEVICE,equilibrium_wigner)

.PHONY: ground_state_wigner
ground_state_wigner:
	$(call CC_SYSTEM_HOST,ground_state_wigner)
	$(call CC_SYSTEM_DEVICE,ground_state_wigner)

.PHONY: equilibrium_classical
equilibrium_classical:
	$(call CC_SYSTEM_HOST,equilibrium_classical)
	$(call CC_SYSTEM_DEVICE,equilibrium_classical)

.PHONY: single_point
single_point:
	$(call CC_SYSTEM_HOST,single_point)
	$(call CC_SYSTEM_DEVICE,single_point)

.PHONY: from_file
from_file:
	$(call CC_SYSTEM_HOST,from_file)
	$(call CC_SYSTEM_DEVICE,from_file)

.PHONY: clean
clean:
	rm *.o *.a