.PHONY: finimap
SDSL_INCLUDE ?= ./sdsl-lite/include/
SDSL_LIB ?= ./sdsl-lite/build/lib/
# The commit this binary is built from, as printed by finimap --version
FINIMAP_VERSION ?= $(shell git rev-parse --short=7 HEAD 2>/dev/null || echo unknown)$(shell git diff --quiet HEAD -- include src Makefile 2>/dev/null || echo -modified)
finimap:
	$(CXX) src/main.cpp src/utilities.cpp src/seqio.cpp -std=c++2a -O2 -I include -I $(SDSL_INCLUDE) -L $(SDSL_LIB) -march=native -DNDEBUG -fopenmp -lz -lsdsl -D MAX_KMER_LENGTH=250 -D FINIMAP_VERSION=\"$(FINIMAP_VERSION)\" -o finimap -Wno-deprecated-declarations