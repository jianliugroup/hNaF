TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

CC_SYSTEM_HOST = $(HOST_CC) $(HOST_CFLAGS) -c ./$(1)/host/host_$(1)_dynamics.c -o host_$(1)_dynamics.o
CC_SYSTEM_DEVICE = $(DEVICE_CC) $(DEVICE_CFLAGS) -c ./$(1)/device/device_$(1)_dynamics.c -o device_$(1)_dynamics.o

.PHONY: all
all: mean_field device_kernel mean_field_cv nafcv fssh naf mash naftw msmash naffssh pcsh nafpcsh mpcsh bcsh nafbcsh
	$(AR) -rcs libdynamics.a *.o
	cp libdynamics.a $(TOPSRCDIR)/$(BUILDDIR)/libdynamics.a

.PHONY: mean_field
mean_field:
	$(call CC_SYSTEM_HOST,mean_field)
	$(call CC_SYSTEM_DEVICE,mean_field)

.PHONY: mean_field_cv
mean_field_cv:
	$(call CC_SYSTEM_HOST,mean_field_cv)
	$(call CC_SYSTEM_DEVICE,mean_field_cv)

.PHONY: nafcv
nafcv:
	$(call CC_SYSTEM_HOST,nafcv)
	$(call CC_SYSTEM_DEVICE,nafcv)

.PHONY: fssh
fssh:
	$(call CC_SYSTEM_HOST,fssh)
	$(call CC_SYSTEM_DEVICE,fssh)

.PHONY: naf
naf:
	$(call CC_SYSTEM_HOST,naf)
	$(call CC_SYSTEM_DEVICE,naf)

.PHONY: mash
mash:
	$(call CC_SYSTEM_HOST,mash)
	$(call CC_SYSTEM_DEVICE,mash)

.PHONY: naftw
naftw:
	$(call CC_SYSTEM_HOST,naftw)
	$(call CC_SYSTEM_DEVICE,naftw)
	
.PHONY: msmash
msmash:
	$(call CC_SYSTEM_HOST,msmash)
	$(call CC_SYSTEM_DEVICE,msmash)
	
.PHONY: device_kernel
device_kernel:
	$(DEVICE_CC) $(DEVICE_CFLAGS) -c ./device_kernel/device_kernel_dynamics.c -o device_kernel_dynamics.o

.PHONY: naffssh
naffssh:
	$(call CC_SYSTEM_HOST,naffssh)
	$(call CC_SYSTEM_DEVICE,naffssh)

.PHONY: pcsh
pcsh:
	$(call CC_SYSTEM_HOST,pcsh)
	$(call CC_SYSTEM_DEVICE,pcsh)

.PHONY: nafpcsh
nafpcsh:
	$(call CC_SYSTEM_HOST,nafpcsh)
	$(call CC_SYSTEM_DEVICE,nafpcsh)

.PHONY: mpcsh
mpcsh:
	$(call CC_SYSTEM_HOST,mpcsh)
	$(call CC_SYSTEM_DEVICE,mpcsh)

.PHONY: nafmpcsh
nafmpcsh:
	$(call CC_SYSTEM_HOST,nafmpcsh)
	$(call CC_SYSTEM_DEVICE,nafmpcsh)

.PHONY: bcsh
bcsh:
	$(call CC_SYSTEM_HOST,bcsh)
	$(call CC_SYSTEM_DEVICE,bcsh)

.PHONY: nafbcsh
nafbcsh:
	$(call CC_SYSTEM_HOST,nafbcsh)
	$(call CC_SYSTEM_DEVICE,nafbcsh)

.PHONY: clean
clean:
	rm *.o *.a