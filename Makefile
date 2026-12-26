CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/wall.c
HEADERS := src/wall.h

.PHONY: all test check clean
all: test_wall

test_wall: $(MODEL) tests/test_wall.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_wall.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_wall
	./test_wall

# Build and tests.
check: all test

clean:
	rm -f test_wall theory_figs
