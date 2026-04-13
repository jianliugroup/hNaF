TOPSRCDIR = ../../..
include $(TOPSRCDIR)/make.inc

objects = host_mt19937_64.o host_mt19937_32.o host_minstd_rand0.o

.PHONY: all
all: $(objects)

$(objects): %.o: %.c
	$(HOST_CC) $(HOST_CFLAGS) -c $< -o $@

.PHONY: clean
clean:
	rm *.o
