CC ?= gcc
CFLAGS = -O3 -std=c11 -Wall -Wextra -pthread

.PHONY: all clean verify-cert

all: c38a_transfer_cpu

c38a_transfer_cpu: c38a_transfer_cpu.c
	$(CC) $(CFLAGS) $< -o $@

verify-cert:
	python3 verify_c38a.py --cert cert_c38a_span20.json

clean:
	rm -f c38a_transfer_cpu
