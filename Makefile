# Generic Makefile for GEMMA
#
# Supported platforms
#
#       Unix / Linux               LNX (default)
#       Mac                        OSX
#       GNU Guix                   GUIX (set to profile)
#
# Compilation options
#       static compilation         FORCE_STATIC
#
# Examples:
#
#    Make GEMMA on Linux without OPENBLAS support:
#
#      make WITH_OPENBLAS=
#
#    Disable debug info and checks (release mode is slightly faster)
#
#      make debug
#
#    Force static compilation
#
#      make static
#
#    Static build may require some extra flags
#
#      make WITH_GFORTRAN=1 EXTRA_FLAGS=-L/gnu/store/741057r2x06zwg6zcmqmdyv51spm6n9i-gfortran-7.5.0-lib/lib static
#
#    Run tests with
#
#      make check
#
#    Run quick (development) tests with
#
#      make fast-check
#
#    Run full (lengthy) tests with
#
#      make check-all
#
#    To compile with CLANG
#
#      make CXX=clang++
#
#    See also the INSTALL.md document in the source tree at
#
#      https://github.com/genetics-statistics/GEMMA/blob/master/INSTALL.md

GEMMA_VERSION = $(shell cat ./VERSION)

# Set this variable to either LNX or OSX
ifeq ($(OS),Windows_NT)
  SYS = WIN
  VGEN = scripts/gen_version_info.cmd
else
  UNAME_S := $(shell uname -s)
  ifeq ($(UNAME_S),Darwin)
    SYS = OSX
  else
    SYS = LNX # default to linux
  endif
  VGEN = scripts/gen_version_info.sh
endif

# Leave blank after "=" to disable; put "= 1" to enable
DIST_NAME              = gemma-$(GEMMA_VERSION)
DEBUG                  = 1                # DEBUG mode, set DEBUG=0 for a release
PROFILING              =                  # Add profiling info
SHOW_COMPILER_WARNINGS =
WITH_OPENBLAS          = 1                # Without OpenBlas uses LAPACK
WITH_ATLAS             =                  # In place of OpenBlas(?)
WITH_LAPACK            =                  # Force linking LAPACK (if OpenBlas lacks it)
WITH_GSLCBLAS          =                  # Force linking gslcblas (if OpenBlas lacks it)
WITH_GFORTRAN          =                  # Add -lgfortran (if OpenBlas does not pull it in)
WITH_CBLAS_SHIM        =                  # CBLAS from src/cblas_shim.cpp over Fortran BLAS (R package)
OPENBLAS_LEGACY        =                  # Using older OpenBlas
FORCE_STATIC           =                  # Static linking of libraries
GCC_FLAGS              = -DHAVE_INLINE -pthread -Wall -std=gnu++11 # extra flags -Wl,--allow-multiple-definition
EXTRA_FLAGS            =

GSL_INCLUDE_PATH =
ifeq ($(SYS), WIN)
  GSL_INCLUDE_PATH = -isystemc:/MinGW/include -LC:/MinGW/lib
  OPENBLAS_INCLUDE_PATH = ../OpenBLAS-v0.2.19-Win64-int32/include -L../OpenBLAS-v0.2.19-Win64-int32/lib
else
  OPENBLAS_INCLUDE_PATH = /usr/local/opt/openblas/include
  ifndef GUIX
    ifdef GUIX_ENVIRONMENT
      GUIX=$(GUIX_ENVIRONMENT)
    endif
  endif
  ifdef GUIX
    # Effectively disable paths for GNU Guix
    OPENBLAS_INCLUDE_PATH = .
    # RPATH = -Xlinker --rpath=$(GUIX)/lib
    ifdef FORCE_STATIC
      LIBS = -L$(GUIX)/lib
    endif
    GUIX_PROFILE =$(realpath $(GUIX))
  endif
endif

# --------------------------------------------------------------------
# Edit below this line with caution
# --------------------------------------------------------------------

BIN_DIR  = ./bin
SRC_DIR  = ./src
TEST_SRC_DIR  = ./test/src

ifdef CXX # CXX defined in environment
  CPP = $(CXX)
  CC = $(CXX)
else
  CPP = g++
endif

ifeq ($(CPP), clang++)
  GCC_FLAGS=-std=c++11 -isystem$(OPENBLAS_INCLUDE_PATH)
  ifdef GUIX
    CPPFLAGS += -I$(GUIX)/include/c++ -I$(GUIX)/include/c++/x86_64-unknown-linux-gnu
  endif
endif

# OpenMP for -threads (v05): used when the compiler and its OpenMP runtime work
# (probed once); WITH_OPENMP=0 builds without it (-threads then runs in one thread).
WITH_OPENMP ?= 1
ifeq ($(WITH_OPENMP),1)
  OPENMP_FLAG := $(shell printf '\043include <omp.h>\nint main(){return omp_get_max_threads() < 0;}\n' | $(CPP) -fopenmp -x c++ - -o /dev/null 2>/dev/null && echo -fopenmp)
endif
CPPFLAGS += $(OPENMP_FLAG)
LIBS += $(OPENMP_FLAG)

# VCF/BCF input (-vcf, v09): optional, make WITH_HTSLIB=1 (htslib >= 1.10, MIT/Expat
# licence). Found through pkg-config if available, else HTSLIB_INCLUDE_PATH and
# HTSLIB_LIB_PATH (or the compiler's default paths). Without it -vcf stops with an error.
WITH_HTSLIB ?=
ifeq ($(WITH_HTSLIB),1)
  HTSLIB_CFLAGS := $(shell pkg-config --cflags htslib 2>/dev/null)
  HTSLIB_LIBS := $(shell pkg-config --libs htslib 2>/dev/null || echo -lhts)
  ifdef HTSLIB_INCLUDE_PATH
    HTSLIB_CFLAGS := -I$(HTSLIB_INCLUDE_PATH)
  endif
  ifdef HTSLIB_LIB_PATH
    HTSLIB_LIBS := -L$(HTSLIB_LIB_PATH) -lhts
  endif
  CPPFLAGS += -DWITH_HTSLIB $(HTSLIB_CFLAGS)
  LIBS += $(HTSLIB_LIBS)
endif

# PLINK 2 .pgen input (-pfile, v10b): optional, make WITH_PGEN=1. Compiles the vendored
# pgenlib (contrib/pgenlib, LGPL-3+, SOURCE.txt); no library to install. On 64-bit
# non-x86 CPUs (Apple arm64) pgenlib needs the system's SIMDe headers (Homebrew simde,
# Debian libsimde-dev). Without it -pfile stops with an error.
WITH_PGEN ?=
PGEN_DIR = ./contrib/pgenlib
ifeq ($(WITH_PGEN),1)
  CPPFLAGS += -DWITH_PGEN -I$(PGEN_DIR) -DIGNORE_BUNDLED_SIMDE
  PGEN_OBJS = $(patsubst %.cc,%.o,$(sort $(wildcard $(PGEN_DIR)/*.cc)))
endif

ifdef WITH_OPENBLAS
  OPENBLAS=1
  # WITH_LAPACK =  # OPENBLAS usually includes LAPACK
  CPPFLAGS += -DOPENBLAS -isystem$(OPENBLAS_INCLUDE_PATH)
  ifdef OPENBLAS_LEGACY
    # Legacy version (mostly for Travis-CI)
    CPPFLAGS += -DOPENBLAS_LEGACY
  endif
else
  ifdef WITH_ATLAS
    CPPFLAGS += -DUSE_BLAS=atlas
  endif
endif

ifneq ($(CXX), clang++)
  # Clang does not like these switches
  debug check fast-check: CPPFLAGS += -Og -Wfatal-errors
endif

debug check fast-check: CPPFLAGS += -g $(GCC_FLAGS) $(GSL_INCLUDE_PATH) -Isrc

profile: CPPFLAGS += -g $(GCC_FLAGS) $(GSL_INCLUDE_PATH) -Isrc

release: CPPFLAGS += -DNDEBUG -g -O3 $(GCC_FLAGS) $(GSL_INCLUDE_PATH) -Isrc

static: CPPFLAGS += -DNDEBUG -g $(GCC_FLAGS) $(GSL_INCLUDE_PATH) -Isrc


ifeq ($(SYS), WIN)
  CPPFLAGS += -Duint="unsigned int" -D__CRT__NO_INLINE -D__STRING="__STRINGIFY" -DWINDOWS -DWITH_GSLCBLAS=1
endif

# make TESTING=1: compile the test hooks (-DGEMMA_TESTING, see src/debug.h); never for releases
ifdef TESTING
  CPPFLAGS += -DGEMMA_TESTING
endif

# make WITH_CBLAS_SHIM=1: define the double-precision CBLAS functions in src/cblas_shim.cpp
# on top of the Fortran BLAS (dgemm_ etc.), as the R package does with R's BLAS
ifdef WITH_CBLAS_SHIM
  CPPFLAGS += -DGEMMA_CBLAS_SHIM
endif

ifdef SHOW_COMPILER_WARNINGS
  CPPFLAGS += -Wall
endif

static: CPPFLAGS += -static

LIBS += -lgsl -lz
ifdef WITH_OPENBLAS
  LIBS += -lopenblas
  ifeq ($(SYS), OSX)
    ifdef WITH_OPENBLAS
      LIBS += -Wl,-L/usr/local/opt/openblas/lib
    endif
  endif
else
  LIBS += -latlas -lcblas -llapack -lblas
endif
ifdef WITH_GSLCBLAS
  LIBS += -lgslcblas
endif
ifdef WITH_GFORTRAN
  LIBS += -lgfortran -lquadmath
endif
ifdef EXTRA_FLAGS
  LIBS += $(EXTRA_FLAGS)
endif

profile: LIBS += -Wl,--no-as-needed -lprofiler -Wl,--as-needed

.PHONY: all test golden-check regression-check bench ruby-check oracle-check rpkg rpkg-stage

OUTPUT = $(BIN_DIR)/gemma

# Detailed libary paths, D for dynamic and S for static

ifdef WITH_LAPACK
  LIBS += -llapack
endif
LIBS_OSX_D_LAPACK = -framework Accelerate

ifdef WITH_LAPACK
  ifeq ($(SYS), OSX)
    LIBS += $(LIBS_OSX_D_LAPACK)
    ifdef WITH_OPENBLAS
      LIBS += -Wl,-L/usr/local/opt/openblas/lib
    endif
  endif
endif

HDR          = $(sort $(wildcard src/*.h)) ./src/version.h
SOURCES      = $(sort $(wildcard src/*.cpp))

# all
OBJS = $(SOURCES:.cpp=.o) $(PGEN_OBJS)

all: release

release: $(OUTPUT)

static: $(OUTPUT)

debug profile: $(OUTPUT)

# src/version.h is generated from VERSION at build time (not tracked in git)
./src/version.h: ./VERSION $(VGEN)
	bash $(VGEN) "$(GUIX_PROFILE)" > $@

$(OUTPUT): $(OBJS)
	$(CPP) $(CPPFLAGS) $(OBJS) $(LIBS) -o $(OUTPUT)

$(OBJS): $(HDR)

# pgenlib (WITH_PGEN=1): its own headers only
$(PGEN_DIR)/%.o: $(PGEN_DIR)/%.cc $(wildcard $(PGEN_DIR)/*.h)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

.SUFFIXES : .cpp .c .o $(SUFFIXES)

# Vendored Catch2 v2 single header (Boost licence); no system Catch2 needed
CATCH_INCLUDE_PATH = ./contrib/catch2-2.13.10
# One test file per topic (test/src/unittests-<topic>.cpp): add new tests as a new file
# here instead of appending to a shared file (avoids silent merge errors at file ends).
UNITTEST_OBJS = $(TEST_SRC_DIR)/unittests-main.o $(TEST_SRC_DIR)/unittests-math.o \
                $(TEST_SRC_DIR)/unittests-memory.o $(TEST_SRC_DIR)/unittests-checks.o \
                $(TEST_SRC_DIR)/unittests-checks-mlbound.o $(TEST_SRC_DIR)/unittests-widv.o \
                $(TEST_SRC_DIR)/unittests-precise-cov.o $(TEST_SRC_DIR)/unittests-ml-contrast.o \
                $(TEST_SRC_DIR)/unittests-error.o $(TEST_SRC_DIR)/unittests-log.o \
                $(TEST_SRC_DIR)/unittests-memfs.o $(TEST_SRC_DIR)/unittests-results.o \
                $(TEST_SRC_DIR)/unittests-api.o $(TEST_SRC_DIR)/unittests-cblas.o
$(UNITTEST_OBJS): CPPFLAGS += -isystem $(CATCH_INCLUDE_PATH)

./bin/unittests-gemma: $(UNITTEST_OBJS) $(OBJS)
	$(CPP) $(CPPFLAGS) $(UNITTEST_OBJS) $(filter-out src/main.o, $(OBJS)) $(LIBS) -o ./bin/unittests-gemma

# R package (R-package/, 1.1): a self-contained source package with GEMMA's sources
# copied into its src/ (like xgboost and lightgbm). `make rpkg-stage` writes the
# package directory build/rpkg/gemma (also what CI publishes to the r-package branch
# for R-universe); `make rpkg` then runs R CMD build there and writes
# build/rpkg/gemma_<version>.tar.gz. RPKG_BUILD_FLAGS are passed to R CMD build
# (e.g. --no-build-vignettes). Install with R CMD INSTALL build/rpkg/gemma_*.tar.gz.
R ?= R
RPKG_STAGE = build/rpkg
RPKG_BUILD_FLAGS =
rpkg-stage: ./src/version.h
	rm -rf $(RPKG_STAGE)
	mkdir -p $(RPKG_STAGE)
	cp -R R-package $(RPKG_STAGE)/gemma
	rm -rf $(RPKG_STAGE)/gemma/src/Makevars $(RPKG_STAGE)/gemma/src/*.o $(RPKG_STAGE)/gemma/src/*.so
	cp $(filter-out src/main.cpp,$(SOURCES)) src/*.h $(RPKG_STAGE)/gemma/src/

rpkg: rpkg-stage
	cd $(RPKG_STAGE) && $(R) CMD build $(RPKG_BUILD_FLAGS) gemma

unittests: all ./bin/unittests-gemma
	./bin/unittests-gemma

fast-check: all unittests ruby-check

# Ruby integration tests (test/dev_tests.rb). The output goes to dev_test.log and the
# screen, and a failing test fails the target (v09: it was piped into tee, which hid the
# exit status). RUBY and DEV_TESTS can be overridden (test/regression/test_make_check.py).
RUBY ?= ruby
DEV_TESTS ?= ./test/dev_tests.rb
ruby-check:
	rm -vf output/*
	$(RUBY) -Eutf-8 -Itest $(DEV_TESTS) > ./dev_test.log 2>&1; rc=$$?; cat ./dev_test.log; exit $$rc

# Note the following tests are not robust for different architectures
old-check: all unittests
	rm -vf test/output/*
	cd test && ./dev_test_suite.sh | tee ../test.log
	grep -q 'success rate: 100%' test.log

# Note the following tests are not robust for different architectures
slow-check: all
	rm -vf test/output/*
	cd test && ./test_suite.sh | tee ../test.log
	grep -q 'success rate: 100%' test.log

# Note the following tests are not robust for different architectures
lengthy-check: all
	rm -vf test/output/*
	cd test && ./lengthy_test_suite.sh | tee ../lengthy_test.log
	grep -q 'success rate: 100%' lengthy_test.log

check: fast-check

# Golden-output regression tests (test/golden/README.md); GOLDEN_THREADS sets BLAS threads
GOLDEN_THREADS ?= 1
golden-check: all
	python3 -B -m unittest discover -s test/golden -p 'test_*.py'
	python3 test/golden/run.py --gemma $(OUTPUT) --out test/golden/output --threads $(GOLDEN_THREADS)

# GEMMA against the stored high-precision reference values (test/oracle/, v09)
oracle-check: all
	GEMMA=$(OUTPUT) python3 -B -m unittest discover -s test/oracle -p 'test_*.py' -v

# Regression tests for fixed issues (test/regression/); GEMMA selects the binary
regression-check: all
	GEMMA=$(OUTPUT) python3 -B -m unittest discover -s test/regression -p 'test_*.py' -v

# Benchmarks on simulated data (test/bench/README.md); dev sizes by default
BENCH_DATA ?= ../data/bench
BENCH_OUT ?= test/bench/output
BENCH_SIZES ?= 1000x10000,1000x100000
BENCH_THREADS ?= 1
bench: all
	python3 -B test/bench/run_bench.py --gemma $(OUTPUT) --data $(BENCH_DATA) --out $(BENCH_OUT) --sizes $(BENCH_SIZES) --threads $(BENCH_THREADS)

clean:
	rm -vf $(SRC_DIR)/*.o
	rm -vf $(SRC_DIR)/*~
	rm -vf $(TEST_SRC_DIR)/*.o
	rm -vf $(PGEN_DIR)/*.o
	rm -vf $(OUTPUT)
	rm -vf ./src/version.h
	rm -vf ./bin/unittests-gemma

DIST_COMMON = *.md LICENSE VERSION Makefile
DIST_SUBDIRS = src doc example bin

tar: version all
	@echo "Creating $(DIST_NAME)"
	mkdir -p ./$(DIST_NAME)
	cp $(DIST_COMMON) ./$(DIST_NAME)/
	cp -r $(DIST_SUBDIRS) ./$(DIST_NAME)/
	tar cvzf $(DIST_NAME).tar.gz ./$(DIST_NAME)/
	rm -r ./$(DIST_NAME)
