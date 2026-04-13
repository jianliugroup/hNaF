TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

.PHONY: all
all: host device
	$(AR) -rcs libnumerical.a ./device/*.o ./host/*.o
	cp libnumerical.a $(TOPSRCDIR)/$(BUILDDIR)/libnumerical.a

.PHONY: host
host:
	$(MAKE) -C host

.PHONY: device
device:
	$(MAKE) -C device

.PHONY: clean
clean:
	rm *.o *.a
	$(MAKE) -C host clean
	$(MAKE) -C device clean
