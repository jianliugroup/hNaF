TOPSRCDIR = ..
include $(TOPSRCDIR)/make.inc

.PHONY: lib
lib: numerical parser factory system nic util eic tcf dynamics

.PHONY: numerical
numerical:
	$(MAKE) -C numerical

.PHONY: parser
parser:
	$(MAKE) -C parser

.PHONY: factory
factory:
	$(MAKE) -C factory

.PHONY: system
system:
	$(MAKE) -C system

.PHONY: nic
nic:
	$(MAKE) -C nic

.PHONY: util
util:
	$(MAKE) -C util

.PHONY: eic
eic:
	$(MAKE) -C eic

.PHONY: tcf
tcf:
	$(MAKE) -C tcf

.PHONY: dynamics
dynamics:
	$(MAKE) -C dynamics

.PHONY: install
install: lib
	$(HOST_CC) -c hNaF_host.c $(HOST_CFLAGS) -o hNaF_host.o
	$(DEVICE_CC) -c hNaF_device.c $(DEVICE_CFLAGS) -o hNaF_device.o
	$(HYBRID_CC) hNaF_host.o hNaF_device.o $(HNAF_LIBS) $(LAPACK_LIBS) $(HYBRID_CFLAGS) -L$(TOPSRCDIR)/$(BUILDDIR) -L$(TOPSRCDIR)/$(LAPACK_PATH) -o $(TOPSRCDIR)/$(BUILDDIR)/hNaF.out

.PHONY: clean
clean:
	rm *.o *.a *.out
	$(MAKE) -C numerical clean
	$(MAKE) -C parser clean
	$(MAKE) -C factory clean
	$(MAKE) -C system clean
	$(MAKE) -C nic clean
	$(MAKE) -C util clean
	$(MAKE) -C eic clean
	$(MAKE) -C tcf clean
	$(MAKE) -C dynamics clean
	