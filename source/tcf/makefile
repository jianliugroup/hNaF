TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

CC_SYSTEM_HOST = $(HOST_CC) $(HOST_CFLAGS) -c ./$(1)/host/host_$(1)_tcf.c -o host_$(1)_tcf.o
CC_SYSTEM_DEVICE = $(DEVICE_CC) $(DEVICE_CFLAGS) -c ./$(1)/device/device_$(1)_tcf.c -o device_$(1)_tcf.o

.PHONY: all
all: meyer_miller nuclear ehrenfest ehrenfest_count mannouch_richardson runeson_manolopoulos x2_window triangle_window uniform_domination nuclear_theta mannouch_richardson_diabatic hill_window triangle_window_offonly
	$(AR) -rcs libtcf.a *.o
	cp libtcf.a $(TOPSRCDIR)/$(BUILDDIR)/libtcf.a

.PHONY: meyer_miller
meyer_miller:
	$(call CC_SYSTEM_HOST,meyer_miller)
	$(call CC_SYSTEM_DEVICE,meyer_miller)

.PHONY: nuclear
nuclear:
	$(call CC_SYSTEM_HOST,nuclear)
	$(call CC_SYSTEM_DEVICE,nuclear)

.PHONY: ehrenfest
ehrenfest:
	$(call CC_SYSTEM_HOST,ehrenfest)
	$(call CC_SYSTEM_DEVICE,ehrenfest)

.PHONY: ehrenfest_count
ehrenfest_count:
	$(call CC_SYSTEM_HOST,ehrenfest_count)
	$(call CC_SYSTEM_DEVICE,ehrenfest_count)

.PHONY: mannouch_richardson
mannouch_richardson:
	$(call CC_SYSTEM_HOST,mannouch_richardson)
	$(call CC_SYSTEM_DEVICE,mannouch_richardson)

.PHONY: runeson_manolopoulos
runeson_manolopoulos:
	$(call CC_SYSTEM_HOST,runeson_manolopoulos)
	$(call CC_SYSTEM_DEVICE,runeson_manolopoulos)

.PHONY: x2_window
x2_window:
	$(call CC_SYSTEM_HOST,x2_window)
	$(call CC_SYSTEM_DEVICE,x2_window)

.PHONY: triangle_window
triangle_window:
	$(call CC_SYSTEM_HOST,triangle_window)
	$(call CC_SYSTEM_DEVICE,triangle_window)

.PHONY: uniform_domination
uniform_domination:
	$(call CC_SYSTEM_HOST,uniform_domination)
	$(call CC_SYSTEM_DEVICE,uniform_domination)
	
.PHONY: nuclear_theta
nuclear_theta:
	$(call CC_SYSTEM_HOST,nuclear_theta)
	$(call CC_SYSTEM_DEVICE,nuclear_theta)

.PHONY: mannouch_richardson_diabatic
mannouch_richardson_diabatic:
	$(call CC_SYSTEM_HOST,mannouch_richardson_diabatic)
	$(call CC_SYSTEM_DEVICE,mannouch_richardson_diabatic)

.PHONY: hill_window
hill_window:
	$(call CC_SYSTEM_HOST,hill_window)
	$(call CC_SYSTEM_DEVICE,hill_window)
	
.PHONY: triangle_window_offonly
triangle_window_offonly:
	$(call CC_SYSTEM_HOST,triangle_window_offonly)
	$(call CC_SYSTEM_DEVICE,triangle_window_offonly)

.PHONY: clean
clean:
	rm *.o *.a