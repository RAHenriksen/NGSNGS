##made by rasmus H 18juli 2022. Its summer!!
#modified by tsk 5dec 2026. its winter
##
## Builds the helper tools in misc/. Some of them link against objects from the
## top-level directory (../*.o); those are (re)built there by the top-level Makefile.
## Accepts the same variables as the top-level Makefile, e.g.
##   make HTSSRC=/path/to/htslib
CC  ?= gcc
CXX ?= g++

ALWAYS_FLAGS=-std=c++11

FLAGS=-O3

# NGSNGS itself needs zlib, libm and pthreads; anything else is what htslib was built with
LIBS = -lz -lm -lpthread

CXXFLAGS += $(FLAGS) $(ALWAYS_FLAGS)

# Adjust $(HTSSRC) to point to your top-level htslib directory
ifdef HTSSRC
$(info HTSSRC defined)
CXXFLAGS += -I$(realpath $(HTSSRC))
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
# a shared libhts brings the libraries it needs itself
HTSLIB = -lhts
endif

# Tools that only need their own source file
STANDALONE  = QualConvert LenConvert MisConvert MetaMisConvert
# Tools that also link against NGSNGS objects from the top-level directory
WITH_NGSNGS = RandRef RandVar RemoveCodon
PROGRAMS    = $(STANDALONE) $(WITH_NGSNGS)

NGSNGS_OBJ  = ../mrand.o ../fasta_sampler.o ../alias_sampler.o ../NGSNGS_misc.o

default: all

all: $(PROGRAMS)

# program: source file (+ top-level objects)
QualConvert:    ReadQualConverter.cpp
LenConvert:     MapDMGlen.cpp
MisConvert:     MapDMGmis.cpp
MetaMisConvert: MetaDMGdeam.cpp
RandRef:        RandRef.cpp     $(NGSNGS_OBJ)
RandVar:        RandVariant.cpp $(NGSNGS_OBJ)
RemoveCodon:    RemoveCodon.cpp $(NGSNGS_OBJ)

$(PROGRAMS):
	$(CXX) -D __WITH_MAIN__ $(CPPFLAGS) $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(HTSLIB) $(LIBS)

# let the top-level Makefile decide whether these objects are up to date
$(NGSNGS_OBJ): FORCE
	$(MAKE) -C .. $(notdir $@)

FORCE:

clean:
	rm -f $(PROGRAMS) *~

.PHONY: default all clean FORCE
