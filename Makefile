##made by rasmus H 18juli 2022. Its summer!!
#modified by tsk 5dec 2026. its vinter
##
## make                      build ngsngs, amplicon and the helper tools in misc/ against a
##                           systemwide htslib (-lhts)
## make HTSSRC=/path/htslib  the same, against a compiled htslib source tree (static libhts.a)
## make ngsngs               build only ngsngs (likewise amplicon, misc)
## make test                 run the test scripts in test/
##
## The usual CPPFLAGS, CXXFLAGS and LDFLAGS are honoured, e.g.
##   make CPPFLAGS=-I/opt/homebrew/include LDFLAGS=-L/opt/homebrew/lib
CC  ?= gcc
CXX ?= g++

ALWAYS_FLAGS=-std=c++11

FLAGS=-O3

# NGSNGS itself needs zlib, libm and pthreads; anything else is what htslib was built with
LIBS = -lz -lm -lpthread

CFLAGS += $(FLAGS)
CXXFLAGS += $(FLAGS) $(ALWAYS_FLAGS)

# Adjust $(HTSSRC) to point to your top-level htslib directory
ifdef HTSSRC
$(info HTSSRC defined)
HTS_INCLUDE = -I$(realpath $(HTSSRC))
# the static library must come before the libraries it depends on (-lz etc.)
HTSLIB = $(realpath $(HTSSRC))/libhts.a
# A static libhts.a needs the libraries htslib was built with (libcurl only if it was).
# htslib's ./configure && make writes them to htslib_static.mk; without that file (htslib
# built without ./configure) link everything htslib may use.
HTS_STATIC_MK = $(wildcard $(realpath $(HTSSRC))/htslib_static.mk)
ifneq "$(HTS_STATIC_MK)" ""
include $(HTS_STATIC_MK)
$(info Linking the libraries htslib was built with: $(HTSLIB_static_LIBS))
LDFLAGS += $(HTSLIB_static_LDFLAGS)
LIBS += $(HTSLIB_static_LIBS)
else
$(info No htslib_static.mk in $(HTSSRC); linking -lbz2 -llzma -lcurl, which htslib may need)
LIBS += -lbz2 -llzma -lcurl
## add isins crypto trick, copied from ANGSD makefile, which is based on something from samtools
CRYPTO_TRY=$(shell echo 'int main(){}'|$(CXX) -x c++ - -lcrypto 1>/dev/null 2>/dev/null; echo $$?)
ifeq "$(CRYPTO_TRY)" "0"
LIBS += -lcrypto
endif
endif
else
$(info HTSSRC not defined, assuming systemwide installation -lhts)
HTS_INCLUDE =
# a shared libhts brings the libraries it needs itself
HTSLIB = -lhts
endif

CSRC = $(wildcard *.c)
CXXSRC = $(wildcard *.cpp)
OBJ = $(CSRC:.c=.o) $(CXXSRC:.cpp=.o)

all: ngsngs amplicon misc

#version, first one found of:
# 1) git checkout: git describe, e.g. v0.9.2.2 on a tag, v0.9.2.2-3-gabc1234(-dirty) after it
# 2) source tarball: the VERSION file, which git archive fills in (see .gitattributes)
# 3) unknown
#the release is the tag part of the version, e.g. v0.9.2.2
ifneq "$(wildcard .git)" ""
PACKAGE_VERSION := $(shell git describe --tags --match 'v[0-9]*' --always --dirty 2>/dev/null)
endif
ifeq "$(PACKAGE_VERSION)" ""
PACKAGE_VERSION := $(shell sed -n 's/^\(v[0-9][^ ]*\).*/\1/p' VERSION 2>/dev/null)
endif
ifeq "$(PACKAGE_VERSION)" ""
PACKAGE_VERSION := unknown
endif
PACKAGE_RELEASE := $(shell echo '$(PACKAGE_VERSION)' | sed -E 's/(-[0-9]+-g[0-9a-f]+)?(-dirty)?$$//')

version.h: $(if $(wildcard version.h),$(if $(findstring "$(PACKAGE_VERSION)",$(shell cat version.h)),,force))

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

AMPLICON_OBJ = mrand.o briggs_roche.o briggs_illumina.o mismatch_profile.o add_indels.o sample_qscores.o amplicon_cli.o NGSNGS_misc.o alias_sampler.o

amplicon: amplicon.cpp $(AMPLICON_OBJ)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(HTS_INCLUDE) $(LDFLAGS) -D __WITH_MAIN_AMPLICON__ $^ -o $@ $(HTSLIB) $(LIBS)

# misc/ links against some of the objects here, so build ngsngs first;
# HTSSRC is made absolute because misc/ is one directory down
misc: ngsngs
	$(MAKE) -C misc $(if $(HTSSRC),HTSSRC=$(realpath $(HTSSRC)))

clean: cleantest
	rm -f ngsngs amplicon *.o *.d version.h a.out
	$(MAKE) -C misc clean

cleantest:
	rm -rf test/out
	rm -f data/reference/*.fai data/reference/*.gzi

test:
	echo "All subprograms is being tested"
	cd test && ./testFiles.sh && ./testVariants.sh && ./testSub.sh && ./testErrors.sh && bash testOutputSafety.sh && bash testMethylation.sh && ./testVcf.sh && ./testCoverage.sh && bash testLinearSampling.sh && bash testRandomStreams.sh && bash testCircularSampling.sh && ./testIndels.sh && ./testAmpliconTags.sh && ./testMisConvert.sh && ./testQualConvert.sh && ./testQualProfile.sh && ./testLongReads.sh

testfiles:
	echo "Subprograms simulating file structure is being tested"
	cd test; ./testFiles.sh

testsub:
	echo "Subprograms simulating nucleotide substitution models is being tested"
	cd test; ./testSub.sh

testvariants:
	echo "Subprograms simulating variants is being tested"
	cd test; ./testVariants.sh

testerrors:
	echo "Rejection of invalid input is being tested"
	cd test; ./testErrors.sh

testvcf:
	echo "-vcf is being tested against an independent computation"
	cd test; ./testVcf.sh

testqual:
	echo "Quality profiles (-q1/-q2) are being tested"
	cd test; ./testQualProfile.sh

testlong:
	echo "Long fragments (no upper limit on the length) are being tested"
	cd test; ./testLongReads.sh

force:

.PHONY: all misc clean cleantest test testfiles testsub testvariants testerrors testvcf testqual testlong force
