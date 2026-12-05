##made by rasmus H 18juli 2022. Its summer!!
#modified by tsk 5dec 2026. its vinter
##
## make                      build ngsngs against a systemwide htslib (-lhts)
## make HTSSRC=/path/htslib  build against a compiled htslib source tree (static libhts.a)
## make -C misc              build the helper tools in misc/
## make test                 run the test scripts in test/
##
## The usual CPPFLAGS, CXXFLAGS and LDFLAGS are honoured, e.g.
##   make CPPFLAGS=-I/opt/homebrew/include LDFLAGS=-L/opt/homebrew/lib
CC  ?= gcc
CXX ?= g++

ALWAYS_FLAGS=-std=c++11

FLAGS=-O3

LIBS = -lz -lm -lbz2 -llzma -lpthread -lcurl

## add isins crypto trick, copied from ANGSD makefile, which is based on something from samtools
CRYPTO_TRY=$(shell echo 'int main(){}'|$(CXX) -x c++ - -lcrypto 1>/dev/null 2>/dev/null; echo $$?)
ifeq "$(CRYPTO_TRY)" "0"
$(info Crypto library is available to link; adding -lcrypto to LIBS)
LIBS += -lcrypto
else
$(info Crypto library is not available to link; will not use -lcrypto)
endif

CFLAGS += $(FLAGS)
CXXFLAGS += $(FLAGS) $(ALWAYS_FLAGS)

# Adjust $(HTSSRC) to point to your top-level htslib directory
ifdef HTSSRC
$(info HTSSRC defined)
HTS_INCLUDE = -I$(realpath $(HTSSRC))
# the static library must come before the libraries it depends on (-lz etc.)
HTSLIB = $(realpath $(HTSSRC))/libhts.a
else
$(info HTSSRC not defined, assuming systemwide installation -lhts)
HTS_INCLUDE =
HTSLIB = -lhts
endif

CSRC = $(wildcard *.c)
CXXSRC = $(wildcard *.cpp)
OBJ = $(CSRC:.c=.o) $(CXXSRC:.cpp=.o)

all: ngsngs

ifneq "$(wildcard .git)" ""
PACKAGE_VERSION := $(shell git describe --always)
PACKAGE_RELEASE := $(shell git describe --tags --abbrev=0)
version.h: $(if $(wildcard version.h),$(if $(findstring "$(PACKAGE_VERSION)",$(shell cat version.h)),,force))
endif

version.h:
	echo '#define NGSNGS_RELEASE "$(PACKAGE_RELEASE)"' > $@
	echo '#define NGSNGS_VERSION "$(PACKAGE_VERSION)"' >> $@

# dependency files written by -MMD on the previous build
-include $(OBJ:.o=.d)

# version.h must exist before anything is compiled (needed for parallel make -j);
# order-only, so a new version only rebuilds the files that include it (via the .d files)
$(OBJ): | version.h

%.o: %.c
	$(CC) -c $(CPPFLAGS) $(CFLAGS) $(HTS_INCLUDE) -MMD -MP $< -o $@

%.o: %.cpp
	$(CXX) -c $(CPPFLAGS) $(CXXFLAGS) $(HTS_INCLUDE) -MMD -MP $< -o $@

ngsngs: $(OBJ)
	$(CXX) $(FLAGS) $(LDFLAGS) -o $@ $(OBJ) $(HTSLIB) $(LIBS)

AMPLICON_OBJ = mrand.o Briggs.o NtSubModels.o add_indels.o sample_qscores.o HelpPage.o Amplicon_cli.o NGSNGS_misc.o RandSampling.o

amplicon: Amplicon.cpp $(AMPLICON_OBJ)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(HTS_INCLUDE) $(LDFLAGS) -D __WITH_MAIN_AMPLICON__ $^ -o $@ $(HTSLIB) $(LIBS)

clean:
	rm -f ngsngs amplicon *.o *.d version.h a.out
	rm -f test/*.fa test/*.fq* test/*.*am test/*.txt

cleantest:
	rm -f test/*.fa test/*.fq* test/*.*am test/*.txt

test:
	echo "All subprograms is being tested"
	cd test && ./testFiles.sh && ./testVariants.sh && ./testSub.sh

testfiles:
	echo "Subprograms simulating file structure is being tested"
	cd test; ./testFiles.sh

testsub:
	echo "Subprograms simulating nucleotide substitution models is being tested"
	cd test; ./testSub.sh

testvariants:
	echo "Subprograms simulating variants is being tested"
	cd test; ./testVariants.sh

force:

.PHONY: all clean cleantest test testfiles testsub testvariants force
