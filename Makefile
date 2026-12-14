# Builds on Linux and macOS with the system compiler; no OpenMP needed.
CC ?= cc
CFLAGS ?= -O3

tanscape-core: tanscape-core.c
	$(CC) $(CFLAGS) -o $@ $< -lm -lpthread

clean:
	rm -f tanscape-core
