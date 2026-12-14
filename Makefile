# Out-of-tree build of the bcftools +mutsigs plugin.
#
#   make BCFTOOLS=/path/to/bcftools-X.Y          # a configured and built bcftools source tree
#   export BCFTOOLS_PLUGINS=$PWD/plugins
#   bcftools +mutsigs ...
#
# Build against the same bcftools release you run, otherwise bcftools warns
# about a version mismatch.

BCFTOOLS ?= bcftools-src
HTSLIB   ?= $(firstword $(wildcard $(BCFTOOLS)/htslib-*) $(BCFTOOLS)/../htslib)
CC       ?= cc
CFLAGS   ?= -O2 -g -Wall

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
PLUGIN_FLAGS = -bundle -bundle_loader $(BCFTOOLS)/bcftools -Wl,-undefined,dynamic_lookup
else
PLUGIN_FLAGS = -fPIC -shared
endif

PLUGINS = plugins/mutsigs.so

all: $(PLUGINS)

check-bcftools:
	@test -f $(BCFTOOLS)/version.h || { echo "No built bcftools tree at BCFTOOLS=$(BCFTOOLS). Run scripts/get-bcftools.sh or pass BCFTOOLS=/path"; exit 1; }

plugins/%.so: plugins/%.c | check-bcftools
	$(CC) $(PLUGIN_FLAGS) $(CFLAGS) -I$(BCFTOOLS) -I$(HTSLIB) $(LDFLAGS) -o $@ $(BCFTOOLS)/version.c $<

test: $(PLUGINS)
	BCFTOOLS_BIN=$(BCFTOOLS)/bcftools ./test/run-tests.sh

clean:
	rm -f plugins/*.so
	rm -rf test/out

.PHONY: all test clean check-bcftools
