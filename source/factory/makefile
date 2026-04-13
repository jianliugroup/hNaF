TOPSRCDIR = ../..
include $(TOPSRCDIR)/make.inc

objects = system_category_factory.o nic_category_factory.o eic_category_factory.o \
	dynamics_category_factory.o tcf_category_factory.o

.PHONY: all
all: $(objects)
	$(AR) -rcs libfactory.a *.o
	cp libfactory.a $(TOPSRCDIR)/$(BUILDDIR)/libfactory.a

$(objects): %.o: %.c
	$(HOST_CC) $(HOST_CFLAGS) -c $< -o $@

.PHONY: clean
clean:
	rm *.o *.out *.a
