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

LIBS = -lz -lm -lbz2 -llzma -lpthread -lcurl

## add isins crypto trick, copied from ANGSD makefile, which is based on something from samtools
CRYPTO_TRY=$(shell echo 'int main(){}'|$(CXX) -x c++ - -lcrypto 1>/dev/null 2>/dev/null; echo $$?)
ifeq "$(CRYPTO_TRY)" "0"
$(info Crypto library is available to link; adding -lcrypto to LIBS)
LIBS += -lcrypto
else
$(info Crypto library is not available to link; will not use -lcrypto)
endif

CXXFLAGS += $(FLAGS) $(ALWAYS_FLAGS)

# Adjust $(HTSSRC) to point to your top-level htslib directory
ifdef HTSSRC
$(info HTSSRC defined)
CXXFLAGS += -I$(realpath $(HTSSRC))
# the static library must come before the libraries it depends on (-lz etc.)
HTSLIB = $(realpath $(HTSSRC))/libhts.a
else
$(info HTSSRC not defined, assuming systemwide installation -lhts)
HTSLIB = -lhts
endif

# Tools that only need their own source file
STANDALONE  = QualConvert LenConvert MisConvert MetaMisConvert VCFtoBED
# Tools that also link against NGSNGS objects from the top-level directory
WITH_NGSNGS = RandRef RandVar RemoveCodon
PROGRAMS    = $(STANDALONE) $(WITH_NGSNGS)

NGSNGS_OBJ  = ../mrand.o ../fasta_sampler.o ../RandSampling.o ../NGSNGS_misc.o

default: all

all: $(PROGRAMS)

# program: source file (+ top-level objects)
QualConvert:    ReadQualConverter.cpp
LenConvert:     MapDMGlen.cpp
MisConvert:     MapDMGmis.cpp
MetaMisConvert: MetaDMGdeam.cpp
VCFtoBED:       VCFtoBED.cpp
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
