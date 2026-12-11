CC = gcc
CFLAGS ?= -O2 -Wall -Wextra

# Recognise both original and uploaded filenames.
SIEVE_SRC := $(or $(firstword $(wildcard smallprimelist.c smallprimelist(1).c)),smallprimelist.c)
RM_SRC := $(or $(firstword $(wildcard rabin-miller.c rabin-miller(1).c)),rabin-miller.c)

# Place executables in the parent directory.
BINDIR = ..

.PHONY: all sieve rabin-miller clean

all: sieve rabin-miller

sieve: $(BINDIR)/sieve
rabin-miller: $(BINDIR)/rabin-miller

$(BINDIR)/sieve: $(SIEVE_SRC) Makefile
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o "$@" "$(SIEVE_SRC)" -lm $(LDLIBS)

$(BINDIR)/rabin-miller: $(RM_SRC) Makefile
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o "$@" "$(RM_SRC)" -lsodium -lgmp -lm $(LDLIBS)

clean:
	$(RM) "$(BINDIR)/sieve" "$(BINDIR)/rabin-miller"
