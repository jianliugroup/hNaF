TOPSRCDIR = .
include $(TOPSRCDIR)/make.inc

.PHONY: all
all: source

.PHONY: source
source:
	$(MAKE) -C source

.PHONY: test
test:
	$(MAKE) -C test

.PHONY: install
install: all
	$(MAKE) -C source install

.PHONY: clean
clean:
	rm *.out *.o *.a
	$(MAKE) -C source clean
	$(MAKE) -C test clean
	rm ./build/*.out ./build/*.o ./build/*.a
