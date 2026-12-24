# INSTALL GEMMA: Genome-wide Efficient Mixed Model Association

## Check version

Simply run gemma once installed

    gemma

and it should give you the version.

## GEMMA dependencies

GEMMA runs on Linux, MAC OSX and Windows (with Docker). The runtime
has the following dependencies:

* C++ tool chain >= 5.5.0 (CI builds with current GCC and Clang, see
  [.github/workflows/ci.yml](.github/workflows/ci.yml))
* GNU Science library (GSL) 2.x (GEMMA dropped support for GSL 1.x)
* blas/openblas
* lapack
* zlib
* optional: htslib >= 1.10 (MIT/Expat licence) for VCF/BCF input (`-vcf`); build with
  `make WITH_HTSLIB=1` (found with `pkg-config htslib`, or set `HTSLIB_INCLUDE_PATH` and
  `HTSLIB_LIB_PATH`). Debian/Ubuntu: `libhts-dev`; Bioconda/conda-forge: `htslib`; Guix:
  `htslib`. Without it GEMMA builds and runs as before and `-vcf` stops with an error.
* optional: PLINK 2 input (`-pfile`) with `make WITH_PGEN=1`, which compiles the pgenlib
  sources included in `contrib/pgenlib/` (LGPL-3+); nothing to install on x86-64. On
  64-bit ARM (Apple M1 and later) pgenlib needs the SIMDe headers: Homebrew `simde`,
  Debian/Ubuntu `libsimde-dev`, conda-forge `simde`. Without it `-pfile` stops with an
  error.

See below for installation on Guix.

## Install GEMMA

### Debian and Ubuntu

GitHub Actions builds and tests GEMMA on Ubuntu 24.04 (GCC and Clang) and macOS arm64
(Homebrew). The packages it installs are listed in
[.github/workflows/ci.yml](.github/workflows/ci.yml).

[![CI](https://github.com/genetics-statistics/GEMMA/actions/workflows/ci.yml/badge.svg)](https://github.com/genetics-statistics/GEMMA/actions/workflows/ci.yml)

### Bioconda

(Note Bioconda install is a work in [progress](https://github.com/genetics-statistics/GEMMA/issues/52)

Recent versions of GEMMA can be installed with
[BioConda](http://ddocent.com/bioconda/) without root permissions using the following
command

    conda install gemma

### FreeBSD

Recent editions of FreeBSD ports include [GEMMA](https://www.freebsd.org/cgi/ports.cgi?query=gemma&stype=all)

### GNU Guix

The GNU Guix package manager can install recent versions of [GEMMA](https://www.gnu.org/software/guix/packages/g.html)
using the following command

    guix install gemma

To build GEMMA from source you can opt to install the build tools with
GNU Guix, the current build container is in [guix.scm](guix.scm). See the first lines on how to create one using `guix shell`.

An alternative is the command line invocation of [guix-dev](./.guix-dev)

    source .guix-dev
    make

Guix allows for easy versioning. To build with an older gcc, for
example:

    guix environment -C guix --ad-hoc gcc-toolchain@9.3.0 gdb gsl openblas zlib bash ld-wrapper perl vim which

### Install with Docker

Recent version of GEMMA come with a 64-bit Docker image that should run
on Linux, Windows and MacOS.

### Install from source

Install listed dependencies (you may want to take hints from
the CI [workflow](.github/workflows/ci.yml)) and run

	make -j 4

(the -j switch builds on 4 cores). For VCF/BCF input (`-vcf`) add `WITH_HTSLIB=1`:

	make -j 4 WITH_HTSLIB=1

`./bin/gemma --version` shows the htslib version (or "not built in"). For PLINK 2
input (`-pfile`) add `WITH_PGEN=1` (both can be given together):

	make -j 4 WITH_HTSLIB=1 WITH_PGEN=1

	time make check

You can run gemma in the debugger with, for example

	gdb --args \
		./bin/gemma -g example/mouse_hs1940.geno.txt.gz \
		-p example/mouse_hs1940.pheno.txt -a example/mouse_hs1940.anno.txt \
		-snps example/snps.txt -nind 400 -loco 1 -gk -debug -o myoutput

Note that if you get <optimized out> warnings on inspecting variables you
should compile with GCC_FLAGS="" to disable optimizations (-O3). E.g.

    make WITH_OPENBLAS=1 GCC_FLAGS=

Other options, such as compiling with warnings, are listed in the
Makefile.

### GNU Guix commands used

Some development examples.  With git bisect build the older versions
of gemma with openblas

    ~/.config/guix/current/bin/guix environment -C guix --ad-hoc gcc gdb gfortran:lib gsl lapack openblas zlib bash ld-wrapper perl ldc
    make clean ; make WITH_OPENBLAS=1 FORCE_DYNAMIC=1 -j 8

or with atlas

    ~/.config/guix/current/bin/guix environment -C guix --ad-hoc gcc gdb gfortran:lib gsl lapack atlas zlib bash ld-wrapper perl ldc
    make clean ; make WITH_OPENBLAS= FORCE_DYNAMIC=1 -j 25

## Known issues

### OpenBLAS 0.3.34 on AMD Zen 4/5: crash with OPENBLAS_CORETYPE

With OpenBLAS 0.3.34 on AMD CPUs with AVX-512 (Zen 4/5: EPYC 9004/9005, Ryzen 7000/9000),
forcing a kernel without AVX-512 (for example `OPENBLAS_CORETYPE=Haswell` or `Zen`) makes
OpenBLAS' matrix products crash with a segmentation fault, in every GEMMA mode. This is an
OpenBLAS bug (OpenMathLib/OpenBLAS#6013, fixed for 0.3.35), not a GEMMA bug; GEMMA prints a
warning at start-up when it sees this combination. The default kernel choice is not
affected. Any of these avoids it:

- leave `OPENBLAS_CORETYPE` unset (OpenBLAS then picks an AVX-512 kernel);
- set `OPENBLAS_L2_SIZE=2048`;
- use OpenBLAS 0.3.33 (`conda install "libopenblas<0.3.34"`) or 0.3.35 and later.

## Run tests

GEMMA includes the shunit2 test framework (version 2.0).

    make check

or

    ./run_tests.sh

## Releases

### Docker release

To distribute GEMMA I made static versions of the binary. A container
can be made instead with, for example

```sh
guix pack -f docker gemma -S /bin=bin
```

which created a container in of size 51MB. Tiny! For more information
see the [Guix manual](https://guix.gnu.org/manual/en/html_node/Invoking-guix-pack.html).


### Static release

To create a static release, locate the gfortran lib and use

    source .guix-dev-static
    make WITH_GFORTRAN=1 EXTRA_FLAGS=-L/gnu/store/741057r2x06zwg6zcmqmdyv51spm6n9i-gfortran-7.5.0-lib/lib static

otherwise OpenBlas will complain with

    undefined reference to `_gfortran_concat_string'

Note you can use guix.scm if you load with

    guix shell -L ~/guix-pjotr -C -D -f guix.scm
