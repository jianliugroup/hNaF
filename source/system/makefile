TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

CC_SYSTEM_HOST = $(HOST_CC) $(HOST_CFLAGS) -c ./$(1)/host/host_$(1)_system.c -o host_$(1)_system.o
CC_SYSTEM_DEVICE = $(DEVICE_CC) $(DEVICE_CFLAGS) -c ./$(1)/device/device_$(1)_system.c -o device_$(1)_system.o

.PHONY: all
all: spin_boson pure_electronic scattering
	$(AR) -rcs libsystem.a *.o
	cp libsystem.a $(TOPSRCDIR)/$(BUILDDIR)/libsystem.a

.PHONY: spin_boson
spin_boson:
	$(call CC_SYSTEM_HOST,spin_boson)
	$(call CC_SYSTEM_DEVICE,spin_boson)

.PHONY: pure_electronic
pure_electronic:
	$(call CC_SYSTEM_HOST,pure_electronic)
	$(call CC_SYSTEM_DEVICE,pure_electronic)

.PHONY: scattering
scattering:
	$(call CC_SYSTEM_HOST,scattering)
	$(call CC_SYSTEM_DEVICE,scattering)

.PHONY: clean
clean:
	rm *.o *.a