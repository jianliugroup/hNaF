TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc


.PHONY: all
all: setup_parser
	$(AR) -rcs libparser.a *.o
	cp libparser.a $(TOPSRCDIR)/$(BUILDDIR)/libparser.a

setup_parser:
	$(HOST_CC) $(HOST_CFLAGS) -c host/host_setup_parser.c -o host_setup_parser.o
	$(DEVICE_CC) $(DEVICE_CFLAGS) -c device/device_setup_parser.c -o device_setup_parser.o

.PHONY: clean
clean:
	rm *.o *.out *.a
