TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

CC_SYSTEM_HOST = $(HOST_CC) $(HOST_CFLAGS) -c ./$(1)/host/host_$(1)_eic.c -o host_$(1)_eic.o
CC_SYSTEM_DEVICE = $(DEVICE_CC) $(DEVICE_CFLAGS) -c ./$(1)/device/device_$(1)_eic.c -o device_$(1)_eic.o

.PHONY: all
all: spherical stiefel single_point uniform_domination triangle_window uniform_domination_rescaled from_file triangle_window_offonly
	$(AR) -rcs libeic.a *.o
	cp libeic.a $(TOPSRCDIR)/$(BUILDDIR)/libeic.a

.PHONY: spherical
spherical:
	$(call CC_SYSTEM_HOST,spherical)
	$(call CC_SYSTEM_DEVICE,spherical)

.PHONY: stiefel
stiefel:
	$(call CC_SYSTEM_HOST,stiefel)
	$(call CC_SYSTEM_DEVICE,stiefel)

.PHONY: single_point
single_point:
	$(call CC_SYSTEM_HOST,single_point)
	$(call CC_SYSTEM_DEVICE,single_point)

.PHONY: uniform_domination
uniform_domination:
	$(call CC_SYSTEM_HOST,uniform_domination)
	$(call CC_SYSTEM_DEVICE,uniform_domination)

.PHONY: triangle_window
triangle_window:
	$(call CC_SYSTEM_HOST,triangle_window)
	$(call CC_SYSTEM_DEVICE,triangle_window)

.PHONY: uniform_domination_rescaled
uniform_domination_rescaled:
	$(call CC_SYSTEM_HOST,uniform_domination_rescaled)
	$(call CC_SYSTEM_DEVICE,uniform_domination_rescaled)

.PHONY: from_file
from_file:
	$(call CC_SYSTEM_HOST,from_file)
	$(call CC_SYSTEM_DEVICE,from_file)
	
.PHONY: triangle_window_offonly
triangle_window_offonly:
	$(call CC_SYSTEM_HOST,triangle_window_offonly)
	$(call CC_SYSTEM_DEVICE,triangle_window_offonly)
	
.PHONY: clean
clean:
	rm *.o *.a