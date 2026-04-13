TOPSRCDIR = ../../..
include $(TOPSRCDIR)/make.inc

objects = device_mt19937_64.o device_mt19937_32.o device_minstd_rand0.o

.PHONY: all
all: $(objects)

$(objects): %.o: %.c
	$(DEVICE_CC) $(DEVICE_CFLAGS) -c $< -o $@

.PHONY: clean
clean:
	rm *.o *.a
